#!/usr/bin/env python3
"""E6693 project (team vertex) - extended analyses for the final report (companion to analyze.py).
Usage: python analyze_extra.py <dir with runs/ and llm_calls_*.jsonl> <out dir>
Writes stats2.tex (macros), tables/*.tex and img/*.pdf. Every number comes from the run logs,
except the pilot-2 period sweep, which is copied from evidence file 05_pilot2.txt (13 measured trials)."""
import json, glob, sys, re, random, statistics as st
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
(OUT / "img").mkdir(parents=True, exist_ok=True); (OUT / "tables").mkdir(exist_ok=True)
ORDER = ["A1", "A2", "A2E", "A3", "A4", "A5"]
NAME = {"A1": "Random", "A2": "TPE", "A2E": "TPE, envelope", "A3": "TPE + rules",
        "A4": "TPE + LLM", "A5": "TPE + LLM, placebo"}
COL = {"A1": "#9a9a9a", "A2": "#257de0", "A2E": "#00b894", "A3": "#f2a600", "A4": "#f47230", "A5": "#ee7fac"}
N = 60
INK, MUT, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "serif", "font.size": 7.5, "axes.edgecolor": MUT, "axes.labelcolor": INK,
                     "xtick.color": MUT, "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "legend.frameon": False})

runs = {}
for f in sorted(glob.glob(str(SRC / "runs" / "*" / "trials.jsonl"))):
    arm, seed = Path(f).parent.name.rsplit("_s", 1)
    rows = [json.loads(l) for l in open(f) if l.strip()]
    if len(rows) == N:
        runs.setdefault(arm, {})[int(seed)] = rows
ARMS = [a for a in ORDER if a in runs]
blogs = {a: {s: [json.loads(l) for l in open(SRC / "runs" / f"{a}_s{s}" / "bounds_log.jsonl")]
             for s in runs[a]} for a in ("A3", "A4", "A5") if a in runs}
mac = {}
KEY = {"A1": "one", "A2": "two", "A2E": "twoE", "A3": "three", "A4": "four", "A5": "five"}

# ---------------------------------------------------------------- arm statistics with spread
L = []
for a in ARMS:
    fin = [r[-1]["best_J"] for r in runs[a].values()]
    sd = st.stdev(fin) if len(fin) > 1 else 0.0
    post = [r for rows in runs[a].values() for r in rows[12:]]
    ret = 100 * sum(r["config"]["retime"] for r in post) / len(post)
    fail = 100 * sum(r["status"] == "timing_fail" for r in post) / len(post)
    rt = st.mean(r["wall_s"] for r in post) / 60
    wall = st.mean(rows[-1]["cum_wall_s"] for rows in runs[a].values()) / 3600
    L.append(f"{a} & {st.mean(fin):.4f} & {sd:.4f} & {ret:.0f} & {fail:.0f} & {rt:.1f} & {wall:.1f} \\\\")
    k = KEY[a]
    mac[f"sd{k}"] = f"{sd:.4f}"; mac[f"retime{k}"] = f"{ret:.0f}"; mac[f"fail{k}"] = f"{fail:.0f}"
    mac[f"trialmin{k}"] = f"{rt:.1f}"; mac[f"wall{k}"] = f"{wall:.1f}"
(OUT / "tables" / "behaviour.tex").write_text("\n".join(L) + "\n")

# time to target: first trial with best J <= threshold
for thr, tag in ((0.93, "ninethree"), (0.92, "ninetwo")):
    for a in ARMS:
        hits = [next((r["i"] + 1 for r in rows if r["best_J"] <= thr), None) for rows in runs[a].values()]
        got = [h for h in hits if h]
        mac[f"ttt{tag}{KEY[a]}"] = f"{len(got)}/{len(hits)}"
        mac[f"tttmed{tag}{KEY[a]}"] = f"{st.median(got):.0f}" if got else "--"
L = [f"{a} & " + " & ".join(f"{mac['ttt'+t+KEY[a]]} ({mac['tttmed'+t+KEY[a]]})" for t in ("ninethree", "ninetwo")) + r" \\"
     for a in ARMS]
(OUT / "tables" / "ttt.tex").write_text("\n".join(L) + "\n")

# ---------------------------------------------------------------- bootstrap: mean difference vs A2
rng = random.Random(6693)
def boot(x, y, paired):
    if paired:
        d = [a - b for a, b in zip(x, y)]
        bs = sorted(st.mean(rng.choice(d) for _ in d) for _ in range(10000))
        m = st.mean(d)
    else:
        bs = sorted(st.mean(rng.choice(x) for _ in x) - st.mean(rng.choice(y) for _ in y) for _ in range(10000))
        m = st.mean(x) - st.mean(y)
    return m, bs[249], bs[9749]
L = []
for a in ARMS:
    if a == "A2":
        continue
    common = sorted(set(runs[a]) & set(runs["A2"]))
    paired = a in ("A1", "A3", "A4", "A5")        # same first 12 trials at equal seed (A2E does not share them)
    x = [runs[a][s][-1]["best_J"] for s in (common if paired else runs[a])]
    y = [runs["A2"][s][-1]["best_J"] for s in (common if paired else runs["A2"])]
    m, lo, hi = boot(x, y, paired)
    mn = lambda v: f"{v:+.4f}".replace("-", "$-$")      # typeset minus, not a hyphen
    L.append(f"{a} & {'paired' if paired else 'unpaired'} & {len(x)} & {mn(m)} & [{mn(lo)}, {mn(hi)}] \\\\")
    mac[f"diff{KEY[a]}"] = mn(m); mac[f"cilo{KEY[a]}"] = mn(lo); mac[f"cihi{KEY[a]}"] = mn(hi)
(OUT / "tables" / "boot.tex").write_text("\n".join(L) + "\n")

# ---------------------------------------------------------------- best configuration per arm
LV = {"medium": "med"}
L = []
for a in ARMS:
    b = min((r for rows in runs[a].values() for r in rows), key=lambda r: r["J"])
    c = b["config"]
    L.append(f"{a} & {c['clk_period']:.0f} & {c['max_trans_frac']:.2f} & {c['GEN_EFF'][:3]}/{c['MAP_EFF'][:3]}/{c['OPT_EFF'][:3]} & "
             f"{'on' if c['retime'] else 'off'} & {c['auto_ungroup']} & {LV.get(c['LEAK_EFF'], c['LEAK_EFF'])} & {b['area']:.0f} & {b['d_eff_ps']:.1f} & "
             f"{b['J']:.4f} \\\\")
(OUT / "tables" / "bestcfg.tex").write_text("\n".join(L) + "\n")

# ---------------------------------------------------------------- knob effects from random search (A1: uniform over the seed range)
uniq = {}
for rows in runs["A1"].values():
    for r in rows:
        if r["status"] != "tool_error":
            uniq[r["hash"]] = r
A1 = list(uniq.values())
mac["nArandomuniq"] = str(len(A1))
groups = []
for k, levels in (("GEN_EFF", ["medium", "high"]), ("MAP_EFF", ["medium", "high"]), ("OPT_EFF", ["high", "extreme"]),
                  ("retime", [False, True]), ("auto_ungroup", ["none", "both"]), ("LEAK_EFF", ["none", "low"])):
    for v in levels:
        js = sorted(r["J"] for r in A1 if r["config"][k] == v)
        groups.append((f"{k} = {str(v).lower()}", js))
for lo, hi in ((300, 340), (340, 380), (380, 420), (420, 461)):
    groups.append((f"clk_period {lo}-{hi - (1 if hi == 461 else 0)}", sorted(r["J"] for r in A1 if lo <= r["config"]["clk_period"] < hi)))
for lo, hi in ((0.10, 0.20), (0.20, 0.301)):
    groups.append((f"max_trans_frac {lo:.2f}-{min(hi, 0.30):.2f}", sorted(r["J"] for r in A1 if lo <= r["config"]["max_trans_frac"] < hi)))
fig, ax = plt.subplots(figsize=(3.45, 3.0))
for i, (lab, js) in enumerate(groups):
    q1, q2, q3 = js[len(js) // 4], st.median(js), js[(3 * len(js)) // 4]
    ax.plot([q1, q3], [i, i], color="#257de0", lw=1.2); ax.plot([q2], [i], "o", color="#257de0", ms=3.5)
    ax.text(1.115, i, f"n={len(js)}", fontsize=5.5, color=MUT, va="center")
ax.set_yticks(range(len(groups)), [g[0] for g in groups], fontsize=6)
ax.invert_yaxis(); ax.set_xlabel("J (median and interquartile range)"); ax.set_xlim(0.9, 1.14); ax.grid(axis="y", visible=False)
for i, rt in enumerate(g[0] for g in groups):
    if rt.startswith("retime = true"):
        mac["retimeonmed"] = f"{st.median(groups[i][1]):.3f}"
    if rt.startswith("retime = false"):
        mac["retimeoffmed"] = f"{st.median(groups[i][1]):.3f}"
fig.tight_layout(); fig.savefig(OUT / "img" / "knobs.pdf"); plt.close(fig)

# ---------------------------------------------------------------- compute-normalised convergence (synchronous-batch wall clock)
grid = [h / 4 for h in range(0, 4 * 12 + 1)]
fig, ax = plt.subplots(figsize=(3.45, 2.1))
for a in ARMS:
    ys = []
    for t in grid:
        vals = []
        for rows in runs[a].values():
            done = [r["best_J"] for r in rows if r["cum_wall_s"] / 3600 <= t]
            vals.append(done[-1] if done else None)
        ys.append(st.median(vals) if all(v is not None for v in vals) else None)
    ax.plot(grid, ys, color=COL[a], lw=1.5, label=a)
ax.set_xlabel("Wall-clock hours (sum of synchronous batch times)"); ax.set_ylabel("Median best J")
ax.set_ylim(0.87, 1.0); ax.set_xlim(0, 12); ax.legend(fontsize=6, ncol=3, loc="upper right")
fig.tight_layout(); fig.savefig(OUT / "img" / "wallclock.pdf"); plt.close(fig)

# ---------------------------------------------------------------- bounds volume over updates
fig, ax = plt.subplots(figsize=(3.45, 1.8))
for a in blogs:
    for s, ups in blogs[a].items():
        ax.plot(range(0, len(ups) + 1), [0.0289] + [u["volume"] for u in ups], color=COL[a], lw=0.9, alpha=0.8,
                label=a if s == min(blogs[a]) else None, marker="o", ms=2)
ax.set_yscale("log"); ax.axhline(1.0, color=MUT, lw=0.5, ls=":")
ax.set_xlabel("Update"); ax.set_ylabel("Volume (fraction of envelope)"); ax.legend(fontsize=6, loc="lower left")
fig.tight_layout(); fig.savefig(OUT / "img" / "volume.pdf"); plt.close(fig)
for a in blogs:
    v = [u["volume"] for ups in blogs[a].values() for u in ups if u["update"] == len(ups)]
    mac[f"volfinal{KEY[a]}"] = f"{st.median(v):.4f}"

# ---------------------------------------------------------------- A3 rule firings
if "A3" in blogs:
    cnt = {"R1": 0, "R2": 0, "R3": 0}; none = 0
    for ups in blogs["A3"].values():
        for u in ups:
            r = u.get("rationale") or ""
            for k in cnt:
                cnt[k] += len(re.findall(rf"\b{k} ", r))
            none += r.startswith("no rule fired") or r.startswith("no change")
    for k, v in cnt.items():
        mac["fire" + {"R1": "one", "R2": "two", "R3": "three"}[k]] = str(v)
    mac["firenone"] = str(none)

# ---------------------------------------------------------------- LLM rationale content and calls
for a in ("A4", "A5"):
    if a not in blogs:
        continue
    ups = [u for s in blogs[a].values() for u in s]
    rat = [(u.get("rationale") or "").lower() for u in ups]
    k = KEY[a]
    mac[f"ratAD{k}"] = str(sum(("area x" in r or "area times" in r or "area*" in r or "area ×" in r) for r in rat))
    mac[f"ratfam{k}"] = str(sum(bool(re.search(r"sa\d|sa\*|u0_w|retime_s", r)) for r in rat))
    mac[f"ratretime{k}"] = str(sum("retim" in r for r in rat))
    mac[f"ratunc{k}"] = str(sum(bool(re.search(r"weak|uncertain|limited evidence|only (one|two|three)|few", r)) for r in rat))
    mac[f"ratn{k}"] = str(len(rat))
    lo_moves = sum(1 for s in blogs[a].values() for u in s if u["external"]["clk_period"][0] < 300)
    mac[f"belowcount{k}"] = str(lo_moves)
    lvl_add = 0
    for s in blogs[a].values():
        for u in s:
            x = u["external"]
            lvl_add += ("medium" in x["LEAK_EFF"] or "high" in x["LEAK_EFF"]) + ("low" in x["GEN_EFF"]) + ("low" in x["MAP_EFF"]) \
                       + ("medium" in x["OPT_EFF"] or "low" in x["OPT_EFF"]) + (x["max_trans_frac"][1] > 0.30) + (x["max_trans_frac"][0] < 0.10) \
                       + (x["clk_period"][1] > 460)
    mac[f"outside{k}"] = str(lvl_add)
L = []
for a in ("A4", "A5"):
    for f in sorted(glob.glob(str(SRC / f"llm_calls_{a}_s*.jsonl"))):
        recs = [json.loads(l) for l in open(f)]
        u = [(r.get("response") or {}).get("usage") or {} for r in recs]
        s = re.search(r"_s(\d+)", f).group(1)
        rej = sum(1 for r in recs if r.get("error"))
        L.append(f"{a} & {s} & {len(recs)} & {rej} & {sum(x.get('input_tokens', 0) for x in u) / 1000:.1f} & "
                 f"{sum(x.get('output_tokens', 0) for x in u) / 1000:.1f} & {st.median(r['elapsed_s'] for r in recs):.0f} \\\\")
(OUT / "tables" / "calls.tex").write_text("\n".join(L) + "\n")

# ---------------------------------------------------------------- pilot-2 period sweep (evidence 05_pilot2.txt, SDC v2)
P2 = [(260, 1345.22, -75.9, 335.9, 1448), (300, 1304.14, -33.8, 333.8, 1166), (320, 1347.70, -21.7, 341.7, 1344),
      (340, 1351.67, -27.3, 367.3, 1218), (360, 1312.10, -16.9, 376.9, 1090), (380, 1251.84, 0.0, 380.0, 436),
      (420, 1125.01, 0.0, 420.0, 282), (460, 1068.80, 0.0, 460.0, 246), (520, 993.90, 0.0, 520.0, 232),
      (600, 967.37, 0.2, 599.8, 223)]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(3.45, 1.75))
T = [p[0] for p in P2]
ax1.plot(T, T, color=MUT, lw=0.7, ls=":")
ax1.plot(T, [p[3] for p in P2], "-o", color="#257de0", lw=1.4, ms=2.8)
ax1.text(600, 560, "T", fontsize=6.5, color=MUT, ha="right"); ax1.text(330, 400, r"$D_{\mathrm{eff}}$", fontsize=6.5, color="#257de0")
ax1.set_xlabel("Requested T (ps)"); ax1.set_ylabel("Achieved delay (ps)")
ax2.plot(T, [p[1] * p[3] / (1251.84 * 380) for p in P2], "-o", color="#f47230", lw=1.4, ms=2.8)
ax2.axhline(1.0, color=MUT, lw=0.5, ls=":")
ax2.set_xlabel("Requested T (ps)"); ax2.set_ylabel("J")
fig.tight_layout(); fig.savefig(OUT / "img" / "sweep.pdf"); plt.close(fig)

# ---------------------------------------------------------------- unique designs: J < 0.90 and the seed range
SEED = {"clk_period": (300, 460), "max_trans_frac": (0.10, 0.30), "GEN_EFF": {"medium", "high"}, "MAP_EFF": {"medium", "high"},
        "OPT_EFF": {"high", "extreme"}, "retime": {False, True}, "auto_ungroup": {"none", "both"}, "LEAK_EFF": {"none", "low"}}
def in_seed(c):
    return all((SEED[k][0] - 1e-9 <= c[k] <= SEED[k][1] + 1e-9) if isinstance(SEED[k], tuple) else c[k] in SEED[k] for k in SEED)
U = {}
for a in ARMS:
    for rows in runs[a].values():
        for r in rows:
            if r["status"] != "tool_error":
                U[r["hash"]] = r
good = [r for r in U.values() if r["J"] < 0.90]
mac["nbelowninety"] = str(len(good)); mac["ninsideninety"] = str(sum(in_seed(r["config"]) for r in good))
mac["outoptninety"] = str(sum(r["config"]["OPT_EFF"] == "medium" for r in good))
mac["outclkninety"] = str(sum(r["config"]["clk_period"] < 300 for r in good))
mac["outleakninety"] = str(sum(r["config"]["LEAK_EFF"] in ("medium", "high") for r in good))
mac["synthhours"] = f"{sum(r['wall_s'] for r in U.values()) / 3600:.0f}"
mac["seedvolpct"] = "2.9"

# ---------------------------------------------------------------- A2E over-constrained trials by effort level
oc = {}
for rows in runs["A2E"].values():
    for r in rows:
        c = r["config"]
        if r["status"] != "tool_error" and c["clk_period"] <= 320 and not c["retime"]:
            oc[r["hash"]] = r
oc = list(oc.values()); mac["nOC"] = str(len(oc))
L = []
for knob, levels, seedset in (("OPT_EFF", ["low", "medium", "high", "extreme"], SEED["OPT_EFF"]),
                              ("LEAK_EFF", ["none", "low", "medium", "high"], SEED["LEAK_EFF"])):
    for v in levels:
        xs = [r for r in oc if r["config"][knob] == v]
        if not xs:
            continue
        mj = st.median(r["J"] for r in xs)
        L.append(f"\\knob{{{knob}}} & {v}{'' if v in seedset else '$^\\dagger$'} & {len(xs)} & {mj:.4f} & {min(r['J'] for r in xs):.4f} & "
                 f"{st.median(r['area'] for r in xs):.0f} & {st.median(r['d_eff_ps'] for r in xs):.1f} \\\\")
        if knob == "OPT_EFF":
            mac[f"ocopt{v}"] = f"{mj:.3f}"
            mac[f"ocoptA{v}"] = f"{st.median(r['area'] for r in xs):.0f}"; mac[f"ocoptD{v}"] = f"{st.median(r['d_eff_ps'] for r in xs):.1f}"
(OUT / "tables" / "overcon.tex").write_text("\n".join(L) + "\n")

# ---------------------------------------------------------------- window homogeneity (what the proposer could see)
CAT = ["GEN_EFF", "MAP_EFF", "OPT_EFF", "retime", "auto_ungroup", "LEAK_EFF"]
UPS = [12, 20, 32, 40, 52]
hom = []
for u in UPS:
    per = []
    for rows in runs["A4"].values():
        win = rows[u - 10:u]
        per.append(sum(len({r["config"][k] for r in win}) == 1 for k in CAT))
    hom.append(st.median(per))
mac["homogfour"] = ", ".join(f"{h:.0f}" for h in hom)

# ---------------------------------------------------------------- level openings and identical prompts (A4, A5)
for a in ("A4", "A5"):
    if a in blogs:
        mac[f"optmed{KEY[a]}"] = str(sum(any(l in u["external"]["OPT_EFF"] for l in ("low", "medium")) for ups in blogs[a].values() for u in ups))
if "A5" in blogs:
    diffs = []; same = 0
    for s5 in sorted(blogs["A5"]):
        d4 = (s5 + 1) % 5
        p5 = json.loads(open(SRC / f"llm_calls_A5_s{s5}.jsonl").readline())
        p4 = json.loads(open(SRC / f"llm_calls_A4_s{d4}.jsonl").readline())
        if p5["prompt"] == p4["prompt"] and p5["system"] == p4["system"]:
            same += 1
            r5 = blogs["A5"][s5][0]["proposed"]; r4 = blogs["A4"][d4][0]["proposed"]   # validated grid form, before damping
            diffs.append(sum(r5[k] != r4[k] for k in r4))
    mac["nsameprompt"] = str(same); mac["samepromptdiff"] = ", ".join(map(str, diffs))
    # where each A5 run ended, relative to its donor and to A4 at the same seed (final clock window)
    dd, do, closer = [], [], 0
    for s5 in sorted(blogs["A5"]):
        w5 = blogs["A5"][s5][-1]["external"]["clk_period"]
        wd = blogs["A4"][(s5 + 1) % 5][-1]["external"]["clk_period"]; wo = blogs["A4"][s5][-1]["external"]["clk_period"]
        dist = lambda x, y: abs(x[0] - y[0]) + abs(x[1] - y[1])
        dd.append(dist(w5, wd)); do.append(dist(w5, wo)); closer += dist(w5, wd) < dist(w5, wo)
    mac["afivedonormax"] = str(max(dd)); mac["afivecloser"] = str(closer)
    mac["afivebasinsplit"] = str(sum(o > 100 for o in do)); mac["afivesplitdist"] = ", ".join(f"{d} vs {o}" for d, o in zip(dd, do) if o > 100)

(OUT / "stats2.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(mac.items())))
print("\n".join(f"{k} = {v}" for k, v in sorted(mac.items())))
