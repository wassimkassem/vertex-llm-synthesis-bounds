#!/usr/bin/env python3
"""E6693 project (team vertex) - Stage B: place and route of the best Stage-A netlists.
v3 (Dec 2): harvest reads metrics/metrics_pnr.json; --root for separate campaigns; --views typ (TT-only setup/hold
views); select --best-per-run (best design of every run, for seed-paired arms); 'views' restores route.db and reports
each analysis view separately plus a clock-cell census. Run/build for the default flow are unchanged from v1.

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
  python stageb.py harvest              write <root>/stageb_results.csv
  python stageb.py views                per-view timing + clock-cell census on every routed design (restores route.db)
"""
import argparse, csv, glob, json, re, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

HOME = Path.home()
PROJ, ROOT = HOME / "proj", HOME / "stageb"
FLOW, DESIGN_REPO = HOME / "da2" / "src" / "flow", HOME / "da2" / "src" / "salsa20"
TRIALS, SEL = ROOT / "trials", ROOT / "selection.json"
VIEWS = "all"                     # "all": course MMMC as shipped; "typ": setup and hold on av_normal_typ only


def set_root(r):
    global ROOT, TRIALS, SEL
    ROOT = Path(r).expanduser(); TRIALS, SEL = ROOT / "trials", ROOT / "selection.json"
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

CENSUS = r"""# vertex Stage B: cell census of the routed design (v2: CCOpt-inserted cells counted apart)
set f [open ../../metrics/vertex_census.txt w]
foreach k {r l sl other r_cts l_cts sl_cts other_cts} { set cnt($k) 0 }
set a 0.0; set odd {}
foreach i [get_db insts] {
    set nm [get_db $i .base_cell.name]
    if {[regexp -nocase {^(TAPCELL|FILLER|DECAP)} $nm]} { continue }
    set v other
    if {[regexp -nocase {_75t_(SL|L|R)$} $nm -> vt]} { set v [string tolower $vt] }
    set inm [get_db $i .name]
    if {[string match -nocase *CTS_* $inm]} { incr cnt(${v}_cts) } else { incr cnt($v); if {$v ne "r" && [llength $odd] < 40} { lappend odd "$inm $nm" } }
    set a [expr {$a + [get_db $i .base_cell.area]}]
}
puts $f "rvt [expr {$cnt(r)+$cnt(r_cts)}]\nlvt [expr {$cnt(l)+$cnt(l_cts)}]\nslvt [expr {$cnt(sl)+$cnt(sl_cts)}]\nother [expr {$cnt(other)+$cnt(other_cts)}]"
puts $f "rvt_cts $cnt(r_cts)\nlvt_cts $cnt(l_cts)\nslvt_cts $cnt(sl_cts)\nother_cts $cnt(other_cts)\nstd_cell_area $a"
close $f
set g [open ../../metrics/vertex_nonrvt_noncts.txt w]; foreach x $odd { puts $g $x }; close $g
puts "VERTEX_CENSUS rvt=$cnt(r)+$cnt(r_cts) lvt=$cnt(l)+$cnt(l_cts) slvt=$cnt(sl)+$cnt(sl_cts) area=$a"
"""

# Restore the routed database and time it once per analysis view (same commands the flow uses), then census v2.
VIEWS_TCL = r"""# vertex Stage B: per-view post-route timing of the saved route.db
global env vars
source ../../input/project_setup.tcl
source ../../code/tcl/adam_flow_procs.tcl
set_asap7_units
read_db ../output/dbs/route.db
enable_metrics -on
source ../../input/plugs/innovus/vertex_census.tcl
foreach v {av_normal_typ av_normal_max av_normal_min} {
    set_analysis_view -setup [list $v] -hold [list $v]
    push_snapshot_stack
    time_design -post_route -report_prefix vtx_$v -report_dir ../report/vertex_views
    time_design -post_route -hold -report_prefix vtx_$v -report_dir ../report/vertex_views
    pop_snapshot_stack
    create_snapshot -name view_$v
    puts "VERTEX_VIEW_DONE $v"
}
write_metric -format json -out_file ../../metrics/vertex_views.json
exit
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
                best[arm][r["hash"]] = dict(r, arm_name=arm)
    chosen = {}
    picks = []
    for arm in sorted(best):
        picks += sorted(best[arm].values(), key=lambda r: r["J"])[:a.top]
    if a.best_per_run:
        for f in sorted(glob.glob(str(PROJ / "runs" / "*" / "trials.jsonl"))):
            rows = [json.loads(l) for l in open(f) if l.strip()]
            ok = [r for r in rows if r["status"] != "tool_error"]
            if len(rows) == 60 and ok:
                b = dict(min(ok, key=lambda r: r["J"])); b["_run"] = Path(f).parent.name
                picks.append(b)
    for r in picks:
        if True:   # one entry per unique netlist; record why it was picked
            e = chosen.setdefault(r["hash"], {"name": r["hash"], "hash": r["hash"], "arms": [], "best_of_runs": [],
                                              "J_A": r["J"], "area_A": r["area"], "D_A": r["d_eff_ps"],
                                              "status_A": r["status"], "config": r["config"]})
            if "_run" in r:
                e["best_of_runs"].append(r["_run"])
            else:
                e["arms"].append(r["arm_name"])
    sel = [{"name": "ref", "hash": None, "arms": ["reference"], "J_A": 1.0, "area_A": 1251.84, "D_A": 380.0,
            "status_A": "ok", "config": REF["config"], "best_of_runs": []}] + sorted(chosen.values(), key=lambda e: e["J_A"])
    ROOT.mkdir(exist_ok=True)
    prev = SEL.read_text() if SEL.exists() else None
    if prev:
        (ROOT / f"selection.prev.{int(time.time())}.json").write_text(prev)
    SEL.write_text(json.dumps(sel, indent=1))
    for e in sel:
        print(f"{e['name']:14s} J_A {e['J_A']:.4f}  T {e['config']['clk_period']:.0f}  arms {','.join(e['arms'])}  best_of {','.join(e.get('best_of_runs', []))}")
    old = {e["name"] for e in json.loads(prev)} if prev else set()
    print(f"{len(sel)} designs ({len(set(e['name'] for e in sel) - old)} new) -> {SEL}")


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
    if VIEWS == "typ":
        mm = (d / "tech" / "mmmc.tcl").read_text()
        mm, k = re.subn(r"set_analysis_view\s*\\\s*\n\s*-setup\s*\{[^}]*\}\s*\\\s*\n\s*-hold\s*\{[^}]*\}",
                        "set_analysis_view -setup { av_normal_typ } -hold { av_normal_typ }", mm, count=1)
        assert k == 1, "mmmc.tcl: set_analysis_view block not found"
        (d / "tech" / "mmmc.tcl").write_text(mm)
    (d / "metrics").mkdir(exist_ok=True)
    (d / "design.json").write_text(json.dumps(dict(e, views=VIEWS), indent=1))
    return d


def route_metrics(d):
    """route.* metrics from Innovus' own metric json (metrics/metrics_pnr.json, written by the flow's snapshot).
    The flow's get_metrics.sh does not produce metrics.csv here because it also expects synthesis metrics
    (metrics_syn.json), and Stage B starts from the Stage-A netlist. Names are prefixed 'route.' as in get_metrics.py."""
    m = {}
    jf = d / "metrics" / "metrics_pnr.json"
    if not jf.exists():
        return m
    try:
        obj = json.load(open(jf))
    except Exception:
        return m
    def walk(o):
        if isinstance(o, dict):
            if o.get("name") == "route" and "metrics" in o:
                for x in o["metrics"]:
                    if x.get("name"):
                        m["route." + x["name"]] = str(x.get("value", "")).split(" ")[0]
            for v in o.values():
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


def views_one(e):
    d = TRIALS / e["name"]
    if not done(d):
        return e["name"], "not routed"
    if (d / "metrics" / "vertex_views.json").exists() and not a_force:
        return e["name"], "done (cached)"
    plugs = d / "input" / "plugs" / "innovus"
    (plugs / "vertex_census.tcl").write_text(CENSUS)
    (d / "vertex_views.tcl").write_text(VIEWS_TCL)
    h = take_host(); t0 = time.time()
    cmd = (f"cd {d} && bash -lc 'source set_paths.sh && cd pnr/work && innovus -stylus -wait 600 "
           f"-files ../../vertex_views.tcl -log ./vertex_views.log' > views.log 2>&1 < /dev/null")
    try:
        subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", h, cmd], stdin=subprocess.DEVNULL,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=3 * 3600)
    except subprocess.TimeoutExpired:
        pass
    finally:
        give_host(h)
    st = "ok" if (d / "metrics" / "vertex_views.json").exists() else "FAILED"
    print(f"{time.strftime('%H:%M')} {e['name']:14s} views {st} on {h} after {(time.time() - t0) / 60:.0f} min", flush=True)
    return e["name"], st


a_force = False


def cmd_views(a):
    global HOSTS, a_force
    a_force = a.force
    sel = json.loads(SEL.read_text())
    if a.only:
        sel = [e for e in sel if e["name"] in a.only]
    if a.hosts:
        HOSTS = a.hosts
    for h in HOSTS:
        _free[h] = SLOTS_PER_HOST
    with ThreadPoolExecutor(max_workers=len(HOSTS) * SLOTS_PER_HOST) as ex:
        res = list(ex.map(views_one, sel))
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
        vj = d / "metrics" / "vertex_views.json"
        if vj.exists():
            obj = json.load(open(vj))
            def walk(o):
                if isinstance(o, dict):
                    if str(o.get("name", "")).startswith("view_") and "metrics" in o:
                        for x in o["metrics"]:
                            if str(x.get("name", "")).startswith("timing.setup.wns") or str(x.get("name", "")).startswith("timing.hold.wns"):
                                m[o["name"] + "." + x["name"]] = str(x.get("value", "")).split(" ")[0]
                    for v in o.values():
                        walk(v)
                elif isinstance(o, list):
                    for v in o:
                        walk(v)
            walk(obj)
        rows.append({"name": e["name"], "arms": ";".join(e["arms"]), "best_of_runs": ";".join(e.get("best_of_runs", [])),
                     "views": VIEWS, "T": e["config"]["clk_period"],
                     "J_A": e["J_A"], "area_A": e["area_A"], "D_A": e["D_A"], "status_A": e["status_A"],
                     **{k: m.get(k) for k in sorted(m)}, **cen})
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("name", "arms", "best_of_runs", "views", "T", "J_A", "area_A", "D_A", "status_A"), k))
    with open(ROOT / "stageb_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f"wrote {ROOT / 'stageb_results.csv'}: {len(rows)} designs, "
          f"{sum(1 for r in rows if r.get('route.timing.setup.wns') is not None)} with route metrics")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["select", "run", "status", "harvest", "views"])
    ap.add_argument("--root", default=str(HOME / "stageb"))
    ap.add_argument("--views", choices=["all", "typ"], default="all")
    ap.add_argument("--best-per-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--hosts", nargs="*")
    a = ap.parse_args()
    set_root(a.root); VIEWS = a.views
    {"views": cmd_views, "select": cmd_select, "run": cmd_run, "status": cmd_status, "harvest": cmd_harvest}[a.cmd](a)
