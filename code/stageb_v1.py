#!/usr/bin/env python3
"""E6693 project (team vertex) - Stage B: place and route of the best Stage-A netlists.

For the top designs of every arm (and the reference), runs the course reference flow's
Innovus steps (import -> floorplan -> place -> cts -> route) on the netlist that Stage A
already synthesized, at the clock that design was synthesized for. Synthesis is NOT rerun.

Per design, under ~/stageb/trials/<name>/:
  copy of the course flow (~/da2/src/flow, tag adam-flow-da2), input/ from the salsa20 design
  repo with project_setup.tcl rewritten for aes_cipher_top, and
  syn/output/aes_cipher_top.syn.v    <- Stage-A netlist (cache/<hash>/outputs/aes_cipher_top_m.v)
  syn/output/aes_cipher_top.syn.sdc  <- Stage-A constraints, rendered with numbers (SDC v2)
  input/plugs/innovus/aes_cipher_top.<step>_pre.tcl   keep optimization on RVT cells (as Stage A)
  input/plugs/innovus/aes_cipher_top.route_post.tcl   VT / cell census of the routed design

Commands:
  python stageb.py select [--top 3]     choose designs, write ~/stageb/selection.json
  python stageb.py run [--only NAME ...] [--hosts ...]
  python stageb.py status
  python stageb.py harvest              write ~/stageb/stageb_results.csv
"""
import argparse, csv, glob, json, re, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

HOME = Path.home()
PROJ, ROOT = HOME / "proj", HOME / "stageb"
FLOW, DESIGN_REPO = HOME / "da2" / "src" / "flow", HOME / "da2" / "src" / "salsa20"
TRIALS, SEL = ROOT / "trials", ROOT / "selection.json"
TOP = "aes_cipher_top"
HOSTS = ["cadpc03", "cadpc05", "cadpc08", "cadpc13", "cadpc09", "cadpc10",
         "cadpc14", "cadpc15", "cadpc16", "cadpc21", "cadpc24", "cadpc11"]
SLOTS_PER_HOST = 2
REF = {"name": "ref", "netlist": PROJ / "pilot2" / "ref" / "outputs" / f"{TOP}_m.v",
       "config": {"clk_period": 380.0, "max_trans_frac": 0.30}}

SDC = """set sdc_version 1.6
set_time_unit -picoseconds 1.0
set_load_unit -femtofarads 1.0
current_design {top}
create_clock -name clk -period {T:.1f} [get_ports clk]
set_max_transition {mt:.3f} [current_design]
set_clock_transition 38.0 [get_clocks clk]
set_input_delay  -max -clock [get_clocks clk] {io:.3f} [remove_from_collection [all_inputs] [get_ports clk]]
set_input_delay  -min -clock [get_clocks clk] 0.0 [remove_from_collection [all_inputs] [get_ports clk]]
set_output_delay -max -clock [get_clocks clk] {io:.3f} [all_outputs]
set_output_delay -min -clock [get_clocks clk] 0.0 [all_outputs]
set_driving_cell -lib_cell BUFx2_ASAP7_75t_R -pin Y [remove_from_collection [all_inputs] [get_ports clk]]
set_load 2.0 [all_outputs]
"""

# Stage A mapped to the RVT library only; the course flow loads SLVT/LVT/RVT. Keep optimization on RVT
# so Stage B checks the Stage-A netlist, not a re-optimized multi-VT one. Physical-only cells are exempt.
RVT_ONLY = r"""# vertex Stage B: RVT-only optimization (Stage A used the RVT library only)
set n 0
foreach bc [get_db base_cells] {
    set nm [get_db $bc .name]
    if {[regexp -nocase {_75t_(SL|L)$} $nm] && ![regexp -nocase {^(TAPCELL|FILLER|DECAP)} $nm]} {
        set_db $bc .dont_use true; incr n
    }
}
puts "VERTEX_RVT_ONLY dont_use set on $n non-RVT cells"
"""

CENSUS = r"""# vertex Stage B: cell census of the routed design
set f [open ../../metrics/vertex_census.txt w]
set cnt(R) 0; set cnt(L) 0; set cnt(SL) 0; set cnt(other) 0; set a 0.0
foreach i [get_db insts] {
    set nm [get_db $i .base_cell.name]
    if {[regexp -nocase {^(TAPCELL|FILLER|DECAP)} $nm]} { continue }
    if {[regexp -nocase {_75t_(SL|L|R)$} $nm -> v]} { incr cnt([string toupper $v]) } else { incr cnt(other) }
    set a [expr {$a + [get_db $i .base_cell.area]}]
}
puts $f "rvt $cnt(R)\nlvt $cnt(L)\nslvt $cnt(SL)\nother $cnt(other)\nstd_cell_area $a"
close $f
puts "VERTEX_CENSUS rvt=$cnt(R) lvt=$cnt(L) slvt=$cnt(SL) other=$cnt(other) area=$a"
"""


def cfg_of(h):
    return json.loads((PROJ / "runs" / "cache" / h / "config.json").read_text())


def cmd_select(a):
    best = {}
    for f in glob.glob(str(PROJ / "runs" / "*" / "trials.jsonl")):
        arm = Path(f).parent.name.rsplit("_s", 1)[0]
        for line in open(f):
            r = json.loads(line)
            if r["status"] == "tool_error":
                continue
            best.setdefault(arm, {})
            if r["hash"] not in best[arm] or r["J"] < best[arm][r["hash"]]["J"]:
                best[arm][r["hash"]] = r
    chosen = {}
    for arm in sorted(best):
        for r in sorted(best[arm].values(), key=lambda r: r["J"])[:a.top]:
            e = chosen.setdefault(r["hash"], {"name": r["hash"], "hash": r["hash"], "arms": [], "J_A": r["J"],
                                              "area_A": r["area"], "D_A": r["d_eff_ps"], "status_A": r["status"],
                                              "config": r["config"]})
            e["arms"].append(arm)
    sel = [{"name": "ref", "hash": None, "arms": ["reference"], "J_A": 1.0, "area_A": 1251.84, "D_A": 380.0,
            "status_A": "ok", "config": REF["config"]}] + sorted(chosen.values(), key=lambda e: e["J_A"])
    ROOT.mkdir(exist_ok=True)
    SEL.write_text(json.dumps(sel, indent=1))
    for e in sel:
        print(f"{e['name']:14s} J_A {e['J_A']:.4f}  T {e['config']['clk_period']:.0f}  arms {','.join(e['arms'])}")
    print(f"{len(sel)} designs -> {SEL}")


def build(e):
    d = TRIALS / e["name"]
    if d.exists():
        shutil.rmtree(d)
    shutil.copytree(FLOW, d, symlinks=True)
    shutil.copytree(DESIGN_REPO, d / "input", symlinks=True, dirs_exist_ok=True)
    for sub in ("RTL", "TB"):
        shutil.rmtree(d / "input" / sub, ignore_errors=True)
    shutil.copytree(PROJ / "rtl" / "aes", d / "input" / "RTL")          # in case a flow script reads the top RTL (pin map)
    ps = (d / "input" / "project_setup.tcl").read_text()
    T = float(e["config"]["clk_period"])
    ps = re.sub(r"(?m)^set TOPCELL\s+\S+", f"set TOPCELL\t\t     {TOP}", ps)
    ps = re.sub(r"(?m)^set clk_period\s+\S+", f"set clk_period       {T:g}", ps)
    ps = re.sub(r'(?m)^set gn::VERILOG_LIST .*$', 'set gn::VERILOG_LIST [list "aes_cipher_top.v" "aes_key_expand_128.v" "aes_rcon.v" "aes_sbox.v"]', ps)
    (d / "input" / "project_setup.tcl").write_text(ps)
    out = d / "syn" / "output"
    out.mkdir(parents=True, exist_ok=True)
    src = REF["netlist"] if e["name"] == "ref" else PROJ / "runs" / "cache" / e["hash"] / "outputs" / f"{TOP}_m.v"
    shutil.copy(src, out / f"{TOP}.syn.v")
    f = float(e["config"]["max_trans_frac"])
    (out / f"{TOP}.syn.sdc").write_text(SDC.format(top=TOP, T=T, mt=f * T, io=0.2 * T))
    plugs = d / "input" / "plugs" / "innovus"
    plugs.mkdir(parents=True, exist_ok=True)
    for step in ("floorplan", "place", "cts", "route"):
        (plugs / f"{TOP}.{step}_pre.tcl").write_text(RVT_ONLY)
    (plugs / f"{TOP}.route_post.tcl").write_text(CENSUS)
    (d / "metrics").mkdir(exist_ok=True)
    (d / "design.json").write_text(json.dumps(e, indent=1))
    return d


def route_metrics(d):
    """route.* metrics from metrics.csv if get_metrics produced it, else from the flow's metric json."""
    m = {}
    csvf = d / "metrics" / "metrics.csv"
    if csvf.exists():
        for row in csv.reader(open(csvf)):
            if len(row) >= 2 and row[0].startswith("route."):
                m[row[0]] = row[1]
    if not m:
        for jf in glob.glob(str(d / "metrics" / "*.json")):
            try:
                obj = json.load(open(jf))
            except Exception:
                continue
            def walk(o):
                if isinstance(o, dict):
                    for k, v in o.items():
                        if isinstance(k, str) and k.startswith("route.") and not isinstance(v, (dict, list)):
                            m[k] = v
                        walk(v)
                elif isinstance(o, list):
                    for v in o:
                        walk(v)
            walk(obj)
    return m


def done(d):
    return "route.timing.setup.wns" in route_metrics(d)


_free, _lock = {}, Lock()


def take_host():
    while True:
        with _lock:
            for h in HOSTS:
                if _free.get(h, 0) > 0:
                    _free[h] -= 1
                    return h
        time.sleep(5)


def give_host(h):
    with _lock:
        _free[h] += 1


def run_one(e):
    d = TRIALS / e["name"]
    if d.exists() and done(d):
        return e["name"], "done (cached)"
    build(e)
    h = take_host()
    t0 = time.time()
    cmd = f"cd {d} && bash -lc 'source set_paths.sh && cd pnr && make route' > run.log 2>&1 < /dev/null"
    try:
        subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", h, cmd],
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       timeout=10 * 3600)
    except subprocess.TimeoutExpired:
        pass
    finally:
        give_host(h)
    (d / "host.txt").write_text(f"{h}\n{time.time() - t0:.0f}\n")
    st = "ok" if done(d) else "FAILED"
    print(f"{time.strftime('%H:%M')} {e['name']:14s} {st} on {h} after {(time.time() - t0) / 60:.0f} min", flush=True)
    return e["name"], st


def cmd_run(a):
    sel = json.loads(SEL.read_text())
    if a.only:
        sel = [e for e in sel if e["name"] in a.only]
    global HOSTS
    if a.hosts:
        HOSTS = a.hosts
    for h in HOSTS:
        _free[h] = SLOTS_PER_HOST
    print(f"{len(sel)} designs on {len(HOSTS)} hosts x {SLOTS_PER_HOST}", flush=True)
    with ThreadPoolExecutor(max_workers=len(HOSTS) * SLOTS_PER_HOST) as ex:
        res = list(ex.map(run_one, sel))
    print("SUMMARY", sum(s.startswith("ok") or s.startswith("done") for _, s in res), "ok of", len(res))


def cmd_status(a):
    for e in json.loads(SEL.read_text()):
        d = TRIALS / e["name"]
        if not d.exists():
            print(f"{e['name']:14s} not started"); continue
        log = (d / "run.log").read_text(errors="replace") if (d / "run.log").exists() else ""
        steps = re.findall(r"Step: (\w+) ended", log)
        print(f"{e['name']:14s} {'DONE' if done(d) else 'running/failed'}  steps: {' '.join(steps) or '-'}")


def cmd_harvest(a):
    rows = []
    for e in json.loads(SEL.read_text()):
        d = TRIALS / e["name"]
        m = route_metrics(d) if d.exists() else {}
        cen = {}
        cf = d / "metrics" / "vertex_census.txt"
        if cf.exists():
            for line in cf.read_text().splitlines():
                k, v = line.split()
                cen["census." + k] = v
        rows.append({"name": e["name"], "arms": ";".join(e["arms"]), "T": e["config"]["clk_period"],
                     "J_A": e["J_A"], "area_A": e["area_A"], "D_A": e["D_A"], "status_A": e["status_A"],
                     **{k: m.get(k) for k in sorted(m)}, **cen})
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("name", "arms", "T", "J_A", "area_A", "D_A", "status_A"), k))
    with open(ROOT / "stageb_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f"wrote {ROOT / 'stageb_results.csv'}: {len(rows)} designs, "
          f"{sum(1 for r in rows if r.get('route.timing.setup.wns') is not None)} with route metrics")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["select", "run", "status", "harvest"])
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--hosts", nargs="*")
    a = ap.parse_args()
    {"select": cmd_select, "run": cmd_run, "status": cmd_status, "harvest": cmd_harvest}[a.cmd](a)
