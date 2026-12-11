#!/usr/bin/env python3
"""E6693 project (team vertex) - every number, table and figure in the final report comes from here.
Usage: python analyze.py <dir with runs/ and llm_calls_*.jsonl> <out dir>"""
import json, glob, sys, statistics as st
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
(OUT / "img").mkdir(parents=True, exist_ok=True); (OUT / "tables").mkdir(exist_ok=True)
ARMS = ["A1", "A2", "A2E", "A3", "A4", "A5"]
NAME = {"A1": "Random", "A2": "TPE", "A2E": "TPE, envelope", "A3": "TPE + rules",
        "A4": "TPE + LLM", "A5": "TPE + LLM, placebo"}
COL = {"A1": "#9a9a9a", "A2": "#257de0", "A2E": "#00b894", "A3": "#f2a600", "A4": "#f47230", "A5": "#ee7fac"}
N = 60

runs = {}
for f in sorted(glob.glob(str(SRC / "runs" / "*" / "trials.jsonl"))):
    name = Path(f).parent.name
    arm, seed = name.rsplit("_s", 1)
    rows = [json.loads(l) for l in open(f) if l.strip()]
    if len(rows) == N:
        runs.setdefault(arm, {})[int(seed)] = rows
ARMS = [a for a in ARMS if a in runs]


def bsf(rows):
    return [r["best_J"] for r in rows]


def med_curve(arm):
    return [st.median(bsf(r)[i] for r in runs[arm].values()) for i in range(N)]


def first_hit(rows):
    return next(r["i"] for r in rows if abs(r["best_J"] - rows[-1]["best_J"]) < 1e-12) + 1


macros = {}
def mac(k, v): macros[k] = v

# ---------------- arm summary ----------------
L = []
for a in ARMS:
    fin = [r[-1]["best_J"] for r in runs[a].values()]
    hit = [first_hit(r) for r in runs[a].values()]
    cpu = [r[-1]["cum_cpu_s"] / 3600 for r in runs[a].values()]
    L.append(f"{a} & {NAME[a]} & {len(fin)} & {st.mean(fin):.4f} & {st.median(fin):.4f} & {min(fin):.4f} & "
             f"{max(fin):.4f} & {st.median(hit):.0f} & {st.mean(cpu):.1f} \\\\")
    k = a.replace("2E", "twoE").replace("1", "one").replace("2", "two").replace("3", "three").replace("4", "four").replace("5", "five")
    mac(f"mean{k}", f"{st.mean(fin):.4f}"); mac(f"med{k}", f"{st.median(fin):.4f}"); mac(f"n{k}", str(len(fin)))
    mac(f"best{k}", f"{min(fin):.4f}"); mac(f"worst{k}", f"{max(fin):.4f}")
(OUT / "tables" / "arms.tex").write_text("\n".join(L) + "\n")

# ---------------- per-seed table ----------------
seeds = sorted({s for a in ARMS for s in runs[a]})
L = []
for s in seeds:
    cells = []
    for a in ARMS:
        r = runs[a].get(s)
        if r is None:
            cells.append("--")
        else:
            v = r[-1]["best_J"]; best_row = min(runs[x][s][-1]["best_J"] for x in ARMS if s in runs[x])
            t = f"{v:.4f}"
            cells.append(r"\textbf{" + t + "}" if abs(v - best_row) < 1e-12 else t)
    L.append(f"{s} & " + " & ".join(cells) + r" \\")
(OUT / "tables" / "seeds.tex").write_text("\n".join(L) + "\n")
(OUT / "tables" / "seeds_table.tex").write_text(
    "\\begin{tabular}{@{}l" + "r" * len(ARMS) + "@{}}\n\\toprule\nSeed & " + " & ".join(ARMS) + " \\\\\n\\midrule\n"
    + "\n".join(L) + "\n\\bottomrule\n\\end{tabular}\n")
(OUT / "tables" / "seeds_head.tex").write_text("Seed & " + " & ".join(ARMS) + r" \\" + "\n")
mac("seedcols", "l" + "r" * len(ARMS))

# paired comparison vs A2 (same seed, same 12 startup trials)
for a in ["A3", "A4", "A5"]:
    if a not in runs:
        continue
    common = sorted(set(runs[a]) & set(runs["A2"]))
    d = [100 * (runs[a][s][-1]["best_J"] / runs["A2"][s][-1]["best_J"] - 1) for s in common]
    k = {"A3": "three", "A4": "four", "A5": "five"}[a]
    mac(f"pair{k}n", str(len(common))); mac(f"pair{k}better", str(sum(x < -1e-9 for x in d)))
    mac(f"pair{k}worse", str(sum(x > 1e-9 for x in d))); mac(f"pair{k}med", f"{st.median(d):+.1f}")

# ---------------- run equivalence S_X(n) vs A2 (proposal eq. 2) ----------------
ref = med_curve("A2")
def S(arm):
    c = med_curve(arm); out = []
    for n in range(12, N + 1):
        m = next((m for m in range(1, N + 1) if ref[m - 1] <= c[n - 1] + 1e-12), None)
        out.append((n, (m if m else N + 1) / n, m is None))
    return out
Sx = {a: S(a) for a in ARMS if a != "A2"}
for a, v in Sx.items():
    k = a.replace("2E", "twoE").replace("1", "one").replace("3", "three").replace("4", "four").replace("5", "five")
    s60 = v[-1]
    mac(f"Ssixty{k}", ("$>$" if s60[2] else "") + f"{s60[1]:.2f}")
mac("medAtwoSixty", f"{ref[-1]:.4f}")
for a, v in Sx.items():
    k = a.replace("2E", "twoE").replace("1", "one").replace("3", "three").replace("4", "four").replace("5", "five")
    cen_from = next((n for n, x, c in v if all(cc for nn, xx, cc in v if nn >= n)), None)
    mac(f"Scens{k}", str(cen_from) if cen_from else "none")
    below = next((n for n, x, c in v if all(xx < 1 for nn, xx, _ in v if nn >= n)), None)
    mac(f"Sbelow{k}", str(below) if below else "none")
    over = [n for n, x, c in v if x > 1.05]
    mac(f"Sover{k}", str(len(over)))

# ---------------- figures ----------------
INK, MUT, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "serif", "font.size": 7.5, "axes.edgecolor": MUT, "axes.labelcolor": INK,
                     "xtick.color": MUT, "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "legend.frameon": False})

fig, ax = plt.subplots(figsize=(3.45, 2.55))
xs = list(range(1, N + 1))
for a in ARMS:
    c = med_curve(a)
    ax.plot(xs, c, color=COL[a], lw=1.6, label=f"{a} {NAME[a]}")
ax.axvline(12, color=MUT, lw=0.6, ls=":")
ax.set_xlabel("Trials (Genus runs)"); ax.set_ylabel("Median best J so far"); ax.set_ylim(0.87, 1.01); ax.set_xlim(1, 60)
ax.legend(fontsize=6, loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.22))
fig.tight_layout(); fig.savefig(OUT / "img" / "curves.pdf"); plt.close(fig)

fig, ax = plt.subplots(figsize=(3.45, 2.0))
for a, v in Sx.items():
    xs_ = [n for n, _, _ in v]; ys_ = [min(x, 3.0) for _, x, _ in v]; cen = [c for _, _, c in v]
    ax.plot(xs_, [y if not c else None for y, c in zip(ys_, cen)], color=COL[a], lw=1.6, label=a)
    ax.plot(xs_, [y if c else None for y, c in zip(ys_, cen)], color=COL[a], lw=1.0, ls=(0, (2, 1.5)))
ax.axhline(1.0, color=MUT, lw=0.8, ls="--")
ax.set_xlabel("Budget n (trials)"); ax.set_ylabel(r"Run equivalence $S_X(n)$ vs A2"); ax.set_xlim(12, 60); ax.set_ylim(0, 3.05)
ax.legend(fontsize=6, ncol=3, loc="upper right")
fig.tight_layout(); fig.savefig(OUT / "img" / "runeq.pdf"); plt.close(fig)

# landscape: every unique trial
uniq = {}
for a in runs.values():
    for rows in a.values():
        for r in rows:
            if r["status"] != "tool_error":
                uniq[r["hash"]] = r
fig, ax = plt.subplots(figsize=(3.45, 2.1))
met = [r for r in uniq.values() if r["status"] == "ok"]; fail = [r for r in uniq.values() if r["status"] == "timing_fail"]
ax.scatter([r["config"]["clk_period"] for r in fail], [r["J"] for r in fail], s=5, color="#257de0", alpha=0.55, lw=0, label="misses timing")
ax.scatter([r["config"]["clk_period"] for r in met], [r["J"] for r in met], s=5, color="#f47230", alpha=0.8, lw=0, label="meets timing")
ax.axvspan(300, 460, color="#000000", alpha=0.05, lw=0); ax.text(455, 0.872, "seed range", ha="right", fontsize=6, color=MUT)
ax.set_xlabel("Constrained clock period T (ps)"); ax.set_ylabel("J"); ax.set_ylim(0.86, 1.2)
ax.legend(fontsize=6, loc="upper left", markerscale=2)
fig.tight_layout(); fig.savefig(OUT / "img" / "landscape.pdf"); plt.close(fig)
mac("nunique", str(len(uniq))); mac("ntrials", str(sum(len(r) for a in runs.values() for r in a.values())))
mac("nruns", str(sum(len(a) for a in runs.values())))
mac("unimet", str(len(met))); mac("unifail", str(len(fail)))

# bounds trajectories (clk_period) for provider arms
parms = [a for a in ("A3", "A4", "A5") if a in runs]
fig, axs = plt.subplots(1, len(parms), figsize=(7.0, 1.95), sharey=True)
axs = axs if len(parms) > 1 else [axs]
for ax, a in zip(axs, parms):
    for s in sorted(runs[a]):
        lf = SRC / "runs" / f"{a}_s{s}" / "bounds_log.jsonl"
        ups = [json.loads(l) for l in open(lf)]
        lo = [300] + [u["external"]["clk_period"][0] for u in ups]; hi = [460] + [u["external"]["clk_period"][1] for u in ups]
        x = [0] + [u["update"] for u in ups]
        ax.fill_between(x, lo, hi, step="post", alpha=0.10, color=COL[a], lw=0)
        ax.step(x, lo, where="post", color=COL[a], lw=1.0); ax.step(x, hi, where="post", color=COL[a], lw=1.0, alpha=0.6)
        ax.text(x[-1] + 0.1, lo[-1], f"s{s}", fontsize=5.5, color=INK, va="center")
    ax.axhline(300, color=MUT, lw=0.6, ls=":")
    ax.set_title({"A3": "A3: rules", "A4": "A4: LLM", "A5": "A5: LLM, placebo"}[a], fontsize=7.5, color=INK); ax.set_xlabel("Update"); ax.set_xlim(0, 5.8)
axs[0].set_ylabel("clk_period bounds (ps)")
fig.tight_layout(); fig.savefig(OUT / "img" / "bounds.pdf"); plt.close(fig)

# ---------------- provider bookkeeping ----------------
for a in ("A3", "A4", "A5"):
    if a not in runs:
        continue
    ups = [json.loads(l) for s in runs[a] for l in open(SRC / "runs" / f"{a}_s{s}" / "bounds_log.jsonl")]
    k = {"A3": "three", "A4": "four", "A5": "five"}[a]
    mac(f"ups{k}", str(len(ups))); mac(f"damped{k}", str(sum(1 for u in ups if (u.get("damp_t") or 1) < 1)))
    mac(f"fallbacks{k}", str(sum(1 for u in ups if u["source"] == "fallback")))
    mac(f"rejected{k}", str(sum(u["n_rejected"] for u in ups)))
    floor = [min(u["external"]["clk_period"][0] for u in [json.loads(l) for l in open(SRC / "runs" / f"{a}_s{s}" / "bounds_log.jsonl")]) for s in runs[a]]
    mac(f"belowfloor{k}", str(sum(f < 300 for f in floor)))
for a in ("A4", "A5"):
    fs = sorted(glob.glob(str(SRC / f"llm_calls_{a}_s*.jsonl")))
    if not fs:
        continue
    recs = [json.loads(l) for f in fs for l in open(f)]
    u = [(r.get("response") or {}).get("usage") or {} for r in recs]
    k = {"A4": "four", "A5": "five"}[a]
    mac(f"calls{k}", str(len(recs))); mac(f"tokin{k}", f"{sum(x.get('input_tokens', 0) for x in u) / 1000:.0f}k")
    mac(f"tokout{k}", f"{sum(x.get('output_tokens', 0) for x in u) / 1000:.0f}k")
    mac(f"lat{k}", f"{st.median(r['elapsed_s'] for r in recs):.0f}")
    # path-group dominance in what the model saw
    tot = r2r = 0
    for r in recs:
        if r.get("feedback") is not None:
            continue
        for sm in json.loads(r["prompt"])["summaries"]:
            w = {g: v for g, v in sm["wns_ps"].items() if isinstance(v, (int, float))}
            if w and min(w.values()) < 0:
                tot += 1; r2r += min(w, key=w.get) == "reg2reg"
    mac(f"failsum{k}", str(tot)); mac(f"failrtwor{k}", str(r2r))

(OUT / "stats.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items())))
print("arms:", {a: len(runs[a]) for a in ARMS}); print("\n".join(f"{k} = {v}" for k, v in sorted(macros.items())))
