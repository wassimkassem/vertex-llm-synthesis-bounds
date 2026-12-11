#!/usr/bin/env python3
"""E6693 project (team vertex) - Stage B (place and route) analysis for the final report, v2.
Usage: python analyze_stageb.py <flow trials dir> <typ trials dir> <selection.json> <dir with runs/> <out dir>
<flow trials dir>: course reference flow as shipped (setup/hold views with the TT, SS and FF libraries);
<typ trials dir>: the same flow with setup and hold on the TT view only (stageb.py --views typ).
Each design folder holds design.json, host.txt, metrics/metrics_pnr.json (Innovus write_metric),
metrics/vertex_census.txt and, for the flow campaign, metrics/vertex_views.json (per-view timing of route.db).
Writes stats3.tex (macros), tables/stageb.tex, tables/stageb_designs.tex, img/stageb.pdf, stageb_results.csv."""
import csv, glob, json, random, sys, statistics as st
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FLOWD, TYPD, SELF, SRC, OUT = (Path(p) for p in sys.argv[1:6])
(OUT / "img").mkdir(parents=True, exist_ok=True); (OUT / "tables").mkdir(exist_ok=True)
ORDER = ["A1", "A2", "A2E", "A3", "A4", "A5"]
COL = {"A1": "#9a9a9a", "A2": "#257de0", "A2E": "#00b894", "A3": "#f2a600", "A4": "#f47230", "A5": "#ee7fac"}
KEY = {"A1": "one", "A2": "two", "A2E": "twoE", "A3": "three", "A4": "four", "A5": "five"}
K = {"reg2reg": 1.0, "in2reg": 0.8, "reg2out": 0.8}      # same achieved-delay definition as Stage A, eq. (1)
SCALE = 16.0                                             # course ASAP7 layout collateral is 4x in x and y (checked at import)
INK, MUT, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "serif", "font.size": 7.5, "axes.edgecolor": MUT, "axes.labelcolor": INK,
                     "xtick.color": MUT, "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "legend.frameon": False})


def step_metrics(jf, prefix):
    """{snapshot name: {metric: value}} for snapshots whose name starts with prefix."""
    out = {}
    def walk(o):
        if isinstance(o, dict):
            if str(o.get("name", "")).startswith(prefix) and "metrics" in o:
                out.setdefault(o["name"], {}).update({m["name"]: m.get("value") for m in o["metrics"] if m.get("name")})
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(json.load(open(jf)))
    return out


def num(s):
    return float(str(s).split()[0])


def rank(v):
    order = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(a, b):
    ra, rb = rank(a), rank(b); ma, mb = st.mean(ra), st.mean(rb)
    return sum((x - ma) * (y - mb) for x, y in zip(ra, rb)) / (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5


def boot_ci(xs, n=10000, seed=0):
    rng = random.Random(seed); m = [st.mean(rng.choices(xs, k=len(xs))) for _ in range(n)]; m.sort()
    return m[int(0.025 * n)], m[int(0.975 * n) - 1]


def load(trials, campaign):
    rows = {}
    for dd in sorted(p for p in trials.iterdir() if (p / "metrics" / "metrics_pnr.json").exists()):
        e = json.load(open(dd / "design.json")); jf = dd / "metrics" / "metrics_pnr.json"
        m = step_metrics(jf, "route")["route"]; pl = step_metrics(jf, "place")["place"]
        T = float(e["config"]["clk_period"])
        wns = {g: 1000 * num(m[f"timing.setup.wns.path_group:{g}"]) for g in K}
        cen = dict(l.split() for l in (dd / "metrics" / "vertex_census.txt").read_text().splitlines())
        host, secs = (dd / "host.txt").read_text().split()
        r = dict(campaign=campaign, name=e["name"], T=T, f=float(e["config"]["max_trans_frac"]),
                 J_A=e["J_A"], area_A=e["area_A"], D_A=e["D_A"], area_B=num(m["design.area.std_cell"]) / SCALE,
                 wns_reg2reg=wns["reg2reg"], wns_in2reg=wns["in2reg"], wns_reg2out=wns["reg2out"],
                 D_B=max(T - wns[g] / K[g] for g in K), hold_wns_ps=1000 * num(m["timing.hold.wns"]),
                 route_drc=int(num(m["route.drc"])), place_tran_nets=int(num(pl["timing.drv.max_tran.nets"])),
                 lvt=int(cen["lvt"]), lvt_cts=int(cen.get("lvt_cts", -1)), slvt=int(cen["slvt"]), other=int(cen["other"]),
                 host=host, minutes=int(secs) / 60)
        vj = dd / "metrics" / "vertex_views.json"
        if vj.exists():
            v = step_metrics(vj, "view_")
            for name, mm in v.items():
                r["wns_reg2reg_" + name.replace("view_av_normal_", "")] = 1000 * num(mm["timing.setup.wns.path_group:reg2reg"])
        rows[r["name"]] = r
    ref = rows["ref"]
    for r in rows.values():
        r["growth_pct"] = 100 * (r["area_B"] / r["area_A"] - 1)
        r["J_B"] = (r["area_B"] / ref["area_B"]) * (r["D_B"] / ref["D_B"])
    return rows


SEL = {e["name"]: e for e in json.load(open(SELF))}
C = {"flow": load(FLOWD, "flow"), "typ": load(TYPD, "typ")}
names = sorted(set(C["flow"]) & set(C["typ"]) & set(SEL))
with open(OUT / "stageb_results.csv", "w", newline="") as fh:
    allrows = [dict(r, arms=";".join(SEL[r["name"]]["arms"]), best_of_runs=";".join(SEL[r["name"]].get("best_of_runs", [])))
               for c in ("typ", "flow") for r in C[c].values() if r["name"] in names]
    keys = sorted({k for r in allrows for k in r}, key=lambda k: (k not in ("campaign", "name", "arms", "best_of_runs"), k))
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(allrows)

tuned = [n for n in names if n != "ref"]
mac = {"sbn": str(len(names)), "sbntuned": str(len(tuned))}
for c, tag in (("typ", "T"), ("flow", "F")):
    R = C[c]; ref = R["ref"]
    mac[f"sb{tag}rhoJ"] = f"{spearman([R[n]['J_A'] for n in tuned], [R[n]['J_B'] for n in tuned]):.2f}"
    mac[f"sb{tag}rhoA"] = f"{spearman([R[n]['area_A'] for n in tuned], [R[n]['area_B'] for n in tuned]):.2f}"
    mac[f"sb{tag}rhoD"] = f"{spearman([R[n]['D_A'] for n in tuned], [R[n]['D_B'] for n in tuned]):.2f}"
    mac[f"sb{tag}rhofJ"] = f"{spearman([R[n]['f'] for n in tuned], [R[n]['J_B'] for n in tuned]):.2f}"
    mac[f"sb{tag}rhoTJ"] = f"{spearman([R[n]['T'] for n in tuned], [R[n]['J_B'] for n in tuned]):.2f}"
    mac[f"sb{tag}beat"] = str(sum(R[n]["J_B"] < 1 for n in tuned))
    b = min(tuned, key=lambda n: R[n]["J_B"]); mac[f"sb{tag}bestJ"] = f"{R[b]['J_B']:.3f}"; mac[f"sb{tag}bestT"] = f"{R[b]['T']:.0f}"
    mac[f"sb{tag}Dmin"] = f"{min(R[n]['D_B'] for n in names):.0f}"; mac[f"sb{tag}Dmax"] = f"{max(R[n]['D_B'] for n in names):.0f}"
    mac[f"sb{tag}Dref"] = f"{ref['D_B']:.0f}"; mac[f"sb{tag}wnsref"] = f"{ref['wns_reg2reg']:.0f}"
    oc = [n for n in tuned if R[n]["T"] <= 320]
    mac[f"sb{tag}Docmin"] = f"{min(R[n]['D_B'] for n in oc):.0f}"; mac[f"sb{tag}Docmax"] = f"{max(R[n]['D_B'] for n in oc):.0f}"
    mac[f"sb{tag}wnsmin"] = f"{min(R[n]['wns_reg2reg'] for n in names):.0f}"; mac[f"sb{tag}wnsmax"] = f"{max(R[n]['wns_reg2reg'] for n in names):.0f}"
    lo = [n for n in tuned if R[n]["f"] <= 0.20]; hi = [n for n in tuned if R[n]["f"] > 0.20]
    mac["sbnlof"] = str(len(lo))
    mac[f"sb{tag}growlo"] = f"{min(R[n]['growth_pct'] for n in lo):.0f}--{max(R[n]['growth_pct'] for n in lo):.0f}"
    mac[f"sb{tag}growhi"] = f"{min(R[n]['growth_pct'] for n in hi):.0f}--{max(R[n]['growth_pct'] for n in hi):.0f}"
    mac[f"sb{tag}growlomed"] = f"{st.median(R[n]['growth_pct'] for n in lo):.0f}"; mac[f"sb{tag}growhimed"] = f"{st.median(R[n]['growth_pct'] for n in hi):.0f}"
    mac[f"sb{tag}growref"] = f"{ref['growth_pct']:.0f}"
    mac[f"sb{tag}tranlo"] = f"{min(R[n]['place_tran_nets'] for n in lo)}--{max(R[n]['place_tran_nets'] for n in lo)}"
    mac[f"sb{tag}tranhi"] = f"{min(R[n]['place_tran_nets'] for n in hi)}--{max(R[n]['place_tran_nets'] for n in hi)}"
    mac[f"sb{tag}holdok"] = str(sum(R[n]["hold_wns_ps"] >= 0 for n in names)); mac[f"sb{tag}holdworst"] = f"{min(R[n]['hold_wns_ps'] for n in names):.0f}"
    mac[f"sb{tag}drcclean"] = str(sum(R[n]["route_drc"] == 0 for n in names)); mac[f"sb{tag}drcmax"] = str(max(R[n]["route_drc"] for n in names))
    mac[f"sb{tag}lvtallcts"] = "yes" if all(R[n]["lvt"] == R[n]["lvt_cts"] for n in names) else "no"
    mac[f"sb{tag}lvt"] = f"{min(R[n]['lvt'] for n in names)}--{max(R[n]['lvt'] for n in names)}"
    mac[f"sb{tag}slvtother"] = str(sum(R[n]["slvt"] + R[n]["other"] for n in names))
    mac[f"sb{tag}minutes"] = f"{min(R[n]['minutes'] for n in names):.0f}--{max(R[n]['minutes'] for n in names):.0f}"
    mac[f"sb{tag}hours"] = f"{sum(R[n]['minutes'] for n in names) / 60:.0f}"
    rel = [n for n in tuned if R[n]["T"] >= 400]
    mac[f"sb{tag}relaxed"] = ", ".join(f"{R[n]['J_B']:.3f}" for n in sorted(rel, key=lambda n: R[n]["T"]))
F = C["flow"]
mac["sbviewsmax"] = str(sum(min(("typ", "max", "min"), key=lambda v: F[n].get("wns_reg2reg_" + v, 9e9)) == "max" for n in names))
mac["sbviewsn"] = str(sum("wns_reg2reg_max" in F[n] for n in names))
mac["sbrefwnstyp"] = f"{F['ref'].get('wns_reg2reg_typ', float('nan')):.0f}"; mac["sbrefwnsmax"] = f"{F['ref'].get('wns_reg2reg_max', float('nan')):.0f}"
mac["sbrefwnsmin"] = f"{F['ref'].get('wns_reg2reg_min', float('nan')):.0f}"

# seed-paired arms: the best Stage-A design of every run
RUNS = {}
for n in names:
    for r in SEL[n].get("best_of_runs", []):
        RUNS[r] = n
pair = {c: {} for c in C}
for c in C:
    for r, n in RUNS.items():
        a, s = r.rsplit("_s", 1); pair[c].setdefault(a, {})[int(s)] = C[c][n]["J_B"]
mac["sbnruns"] = str(len(RUNS))
L = []
for a in ORDER:
    if a not in pair["typ"]:
        continue
    seeds = sorted(pair["typ"][a])
    ja = st.mean(min(json.loads(l)["J"] for l in open(SRC / "runs" / f"{a}_s{s}" / "trials.jsonl") if json.loads(l)["status"] != "tool_error") for s in seeds)
    cells = [a, str(len(seeds)), f"{ja:.3f}"]
    for c in ("typ", "flow"):
        v = pair[c][a]; m = st.mean(v.values()); cells.append(f"{m:.3f}")
        mac[f"sbpair{c}{KEY[a]}"] = f"{m:.3f}"
        if a == "A2":
            cells.append("--")
        else:
            if a == "A2E":   # unpaired, as in Stage A (different startup)
                rng = random.Random(1); A2v = list(pair[c]["A2"].values()); Av = list(v.values())
                ds = sorted(st.mean(rng.choices(Av, k=len(Av))) - st.mean(rng.choices(A2v, k=len(A2v))) for _ in range(10000))
                lo_, hi_ = ds[250], ds[9749]
            else:
                lo_, hi_ = boot_ci([v[s] - pair[c]["A2"][s] for s in seeds if s in pair[c]["A2"]])
            ci = f"[{lo_:+.3f}, {hi_:+.3f}]".replace("-", "$-$")
            cells.append(ci); mac[f"sbci{c}{KEY[a]}"] = ci
    L.append(" & ".join(cells) + " \\\\")
(OUT / "tables" / "stageb.tex").write_text("\n".join(L) + "\n")

# Stage A: the same knob in the over-constrained synthesis trials (T <= 320 ps, no retiming), unique designs
U = {}
for fn in glob.glob(str(SRC / "runs" / "*" / "trials.jsonl")):
    for l in open(fn):
        if l.strip():
            t = json.loads(l)
            if t["status"] != "tool_error":
                U[t["hash"]] = t
oc = [t for t in U.values() if t["config"]["clk_period"] <= 320 and not t["config"]["retime"]]
mac["sbAnoc"] = str(len(oc))
mac["sbArhofJ"] = f"{spearman([t['config']['max_trans_frac'] for t in oc], [t['J'] for t in oc]):.2f}"
mac["sbAmedlo"] = f"{st.median(t['J'] for t in oc if t['config']['max_trans_frac'] <= 0.20):.3f}"
mac["sbAmedhi"] = f"{st.median(t['J'] for t in oc if t['config']['max_trans_frac'] >= 0.25):.3f}"
def final_f(arm):
    out = []
    for fn in sorted(glob.glob(str(SRC / "runs" / f"{arm}_s*" / "bounds_log.jsonl"))):
        ups = [json.loads(l) for l in open(fn) if l.strip()]
        out.append(ups[-1]["external"]["max_trans_frac"])
    return out
f3, f4 = final_f("A3"), final_f("A4")
mac["sbthreefdown"] = str(sum(w[1] < 0.30 for w in f3)); mac["sbthreen"] = str(len(f3))
mac["sbfourfup"] = str(sum(w[0] >= 0.22 for w in f4)); mac["sbfourn"] = str(len(f4))

# per-design table for the supplement
L = []
for n in sorted(names, key=lambda n: C["typ"][n]["J_B"]):
    t, f_ = C["typ"][n], C["flow"][n]; e = SEL[n]
    why = ", ".join(e["arms"] + [r.replace("_s", " s") for r in e.get("best_of_runs", [])]).replace("reference", "ref.")
    L.append(f"{n[:6]} & {why} & {t['T']:.0f} & {t['f']:.2f} & {t['J_A']:.4f} & {t['growth_pct']:.0f} & {t['D_B']:.0f} & {t['J_B']:.3f} & "
             f"{f_['growth_pct']:.0f} & {f_['D_B']:.0f} & {f_['J_B']:.3f} & {f_['place_tran_nets']} & {f_.get('wns_reg2reg_typ', float('nan')):.0f}/"
             f"{f_.get('wns_reg2reg_max', float('nan')):.0f}/{f_.get('wns_reg2reg_min', float('nan')):.0f}".replace("-", "$-$") + " \\\\")
(OUT / "tables" / "stageb_designs.tex").write_text("\n".join(L) + "\n")

# figure: (a) Stage A J vs routed J_B (TT campaign); (b) area growth vs max_trans_frac, both campaigns
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(3.45, 2.05))
T_ = C["typ"]
prim = {}
for n in tuned:
    e = SEL[n]; arms = e["arms"] or [r.rsplit("_s", 1)[0] for r in e.get("best_of_runs", [])]
    prim[n] = arms[0]
for a in ORDER:
    xs = [n for n in tuned if prim[n] == a]
    ax1.scatter([T_[n]["J_A"] for n in xs], [T_[n]["J_B"] for n in xs], s=16, color=COL[a], edgecolor="white", lw=0.5, label=a, zorder=3)
ax1.axhline(1.0, color=MUT, lw=0.6, ls=":")
ax1.set_xlabel("$J$, Stage A (synthesis)"); ax1.set_ylabel("$J_B$, routed (TT)")
for c, mk, lab in (("typ", "o", "TT only"), ("flow", "^", "3 corners")):
    R = C[c]
    ax2.scatter([R[n]["f"] for n in tuned], [R[n]["growth_pct"] for n in tuned], s=14, marker=mk,
                facecolor="#257de0" if c == "typ" else "none", edgecolor="#257de0" if c == "typ" else "#f47230", lw=0.7, label=lab, zorder=3)
ax2.set_xlabel("$f$ (max_trans_frac)"); ax2.set_ylabel("Cell-area growth (%)")
ax2.set_xticks([0.1, 0.2, 0.3, 0.4]); ax2.set_xlim(0.06, 0.40)
ax2.legend(fontsize=5.5, loc="upper right", handletextpad=0.1)
fig.tight_layout(rect=(0, 0.1, 1, 1))
h, l = ax1.get_legend_handles_labels()
fig.legend(h, l, fontsize=5.8, ncol=6, loc="lower center", bbox_to_anchor=(0.5, 0.0), handletextpad=0.05, columnspacing=0.8)
fig.savefig(OUT / "img" / "stageb.pdf"); plt.close(fig)

(OUT / "stats3.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(mac.items())))
print("\n".join(f"{k} = {v}" for k, v in sorted(mac.items())))
