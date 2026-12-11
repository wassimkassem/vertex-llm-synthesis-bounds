#!/usr/bin/env python3
"""E6693 project (team vertex) - inputs for the supplementary material.
Usage: python analyze_supp.py <dir with runs/ and llm_calls_*.jsonl> <out dir> [<stageb_results.csv>]
Writes tables/allbounds.tex (every accepted bounds update), tables/system_prompt.txt and
tables/example_summary.json (verbatim from the A4 seed 0 call log), and tables/stageb_designs.tex."""
import csv, glob, json, sys
from pathlib import Path

SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
(OUT / "tables").mkdir(parents=True, exist_ok=True)
AB = {"low": "lo", "medium": "me", "high": "hi", "extreme": "ex", "none": "no", "both": "bo", False: "F", True: "T"}


def lv(xs):
    return "/".join(AB.get(x, str(x)) for x in xs)


rows = []
for arm in ("A3", "A4", "A5"):
    for fn in sorted(glob.glob(str(SRC / "runs" / f"{arm}_s*" / "bounds_log.jsonl"))):
        seed = Path(fn).parent.name.rsplit("_s", 1)[1]
        for line in open(fn):
            if not line.strip():
                continue
            u = json.loads(line); x = u["external"]
            t = float(u.get("damp_t") or 1.0)
            rows.append(f"{arm} & {seed} & {u['update']} & {x['clk_period'][0]:.0f}--{x['clk_period'][1]:.0f} & "
                        f"{x['max_trans_frac'][0]:.2f}--{x['max_trans_frac'][1]:.2f} & {lv(x['GEN_EFF'])} & {lv(x['MAP_EFF'])} & "
                        f"{lv(x['OPT_EFF'])} & {lv(x['retime'])} & {lv(x['auto_ungroup'])} & {lv(x['LEAK_EFF'])} & "
                        f"{float(u['volume']):.4f} & {'' if t >= 1 else f'{t:.2f}'} & {u.get('n_rejected', 0)} \\\\")
(OUT / "tables" / "allbounds.tex").write_text("\n".join(rows) + "\n")

rec = json.loads(open(SRC / "llm_calls_A4_s0.jsonl").readline())
(OUT / "tables" / "system_prompt.txt").write_text(rec["system"].rstrip() + "\n")
summ = next(s for s in json.loads(rec["prompt"])["summaries"] if s["trial_id"] == 3)
summ = dict(summ, top_violators=summ["top_violators"][:2])
(OUT / "tables" / "example_summary.json").write_text(json.dumps(summ, indent=1) + "\n")

if len(sys.argv) > 3:
    L = []
    for r in sorted(csv.DictReader(open(sys.argv[3])), key=lambda r: float(r["J_B"])):
        L.append(f"{r['name'][:6]} & {r['arms'].replace('reference', 'ref.')} & {float(r['T']):.0f} & {float(r['f']):.2f} & "
                 f"{float(r['J_A']):.4f} & {float(r['area_B']):.0f} & {float(r['growth_pct']):.0f} & {float(r['wns_reg2reg']):.0f} & "
                 f"{float(r['D_B']):.0f} & {float(r['J_B']):.3f} & {r['place_tran_nets']} & {float(r['hold_wns_ps']):.0f} & "
                 f"{r['route_drc']} & {r['lvt']} & {float(r['minutes']):.0f} \\\\")
    (OUT / "tables" / "stageb_designs.tex").write_text("\n".join(L) + "\n")
print(len(rows), "bounds updates")
