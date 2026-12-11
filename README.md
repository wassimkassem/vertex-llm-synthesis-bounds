<p align="center"><img src="docs/slides/slide-01.png" alt="When the search space is the problem" width="100%"></p>

# When the Search Space Is the Problem

**A controlled study of LLM-proposed bounds for synthesis-parameter tuning**

Wassim Kassem and Xingcan Chen · Department of Electrical Engineering, Columbia University · EECS E6693, Fall 2026

[Paper (6 pages)](paper/vertex_final_report.pdf) · [Supplement](paper/supplement.pdf) · [Slides (PDF)](presentation/vertex_final_presentation.pdf) · [Slides (PowerPoint)](presentation/vertex_final_presentation.pptx)

---

Recent work puts large language models inside EDA tuning loops and lets the model pick configurations. That mixes two jobs: reading tool reports and acting as a sampler. This project separates them. A fixed Optuna TPE sampler picks every configuration of eight Cadence Genus parameters for an AES-128 core on ASAP7. A proposer (frozen rules, Claude Sonnet, or Claude Sonnet fed another run's reports) may only move the bounds TPE searches inside, once every 10 trials.

| | |
|---|---|
| Tuning runs | 30 (6 arms × 5 seeds, 60 trials each) |
| Trials | 1,800 (1,480 unique syntheses, 478 synthesis hours, 0 tool errors) |
| Routed designs | 70 (35 netlists × 2 place-and-route campaigns, 195 router hours) |
| Tools | Cadence Genus and Innovus 21.16, ASAP7 RVT, Optuna 3.3 TPE, Claude Sonnet |

## What we found

1. **The search space mattered more than any proposer.** TPE over the full envelope (A2E) beat TPE in the expert seed range (A2) by 0.028 in mean J, or 3.0% (95% bootstrap interval of the difference [−0.041, −0.014]). A2E's worst seed (0.9127) beat A2's best (0.9156). All 27 designs with J < 0.90 use an optimization effort below the expert range, and none of them lies inside the seed range.
2. **The LLM was level with plain TPE.** A4 against A2: −0.0011 [−0.0107, +0.0122]. It lowered the clock floor below the seed range on its own in 11 of 25 updates, but in 0 of 25 updates did it open an optimization effort below `high`, which is where the best designs were.
3. **The model does act on the reports, including misleading ones.** Placebo runs (A5) read the reports of a different A4 run. Their final clock windows ended within 17 ps of their donor's in all five seeds, while two of them sat 231 and 248 ps away from where the same seed went on its own reports. Five byte-identical prompts returned bounds that differed in 2 to 4 of the 8 ranges.
4. **Synthesis J is a weak proxy for routed J.** Spearman ρ between synthesis J and routed J is 0.21 at TT. At TT, routed delay collapses to 410 to 460 ps for every design, so routed J follows area, and area growth is driven by the transition limit (ρ between `max_trans_frac` and routed J: −0.73 at TT, −0.90 with three corners). After routing, the LLM arm has the lowest mean J in both campaigns; its paired interval against A2 excludes zero only with three corners.

## Setup

**Objective** (lower is better; J < 1 beats the reference configuration):

$$J = \frac{A}{A_0}\cdot\frac{D_\mathrm{eff}}{T_0},\qquad A_0 = 1251.84,\quad T_0 = 380\ \mathrm{ps}$$

A is cell area and D<sub>eff</sub> the delay the design achieved. A run that misses its clock is scored by the delay it reached, not penalized as a failure.

**Search space.** The seed range is what an expert would write down: the closure period ±20% and default-adjacent efforts. It covers 2.9% of the envelope grid. The envelope is a hard limit for every arm.

| Knob | Seed range | Envelope |
|---|---|---|
| Clock period (ps) | 300 to 460 | 240 to 600 |
| Max transition fraction f | 0.10 to 0.30 | 0.05 to 0.40 |
| Generic effort, map effort | medium, high | low to high |
| Opt effort | high, extreme | low to extreme |
| Retiming | off, on | off, on |
| Auto-ungrouping | none, both | none, both |
| Leakage effort | none, low | none to high |

**Arms.** Same startup, cache, budget and seeds across arms. All arms except A2E share their first 12 trials at equal seed.

| Arm | Sampler | Bounds |
|---|---|---|
| A1 | Random | Seed range, fixed |
| A2 | TPE | Seed range, fixed (the control) |
| A2E | TPE | Full envelope, fixed |
| A3 | TPE | Moved by three frozen report-reading rules |
| A4 | TPE | Moved by Claude Sonnet reading the last ten report summaries |
| A5 | TPE | Moved by Claude Sonnet reading another A4 run's reports (placebo) |

<p align="center"><img src="docs/slides/slide-05.png" alt="Search loop" width="85%"></p>

The proposer never sees an objective value and never names a configuration. Every proposal passes a validator (envelope, contiguous level lists) and a trust region before TPE uses it.

## Results

### Stage A: synthesis

Best J after 60 trials, 5 seeds per arm.

| Arm | Mean | Median | Best | Worst | Δ mean vs A2 | 95% interval |
|---|---|---|---|---|---|---|
| A1 Random | 0.9161 | 0.9139 | 0.9080 | 0.9230 | −0.0089 | [−0.0155, −0.0007] |
| A2 TPE | 0.9250 | 0.9223 | 0.9156 | 0.9429 | | |
| **A2E TPE, envelope** | **0.8972** | **0.8954** | 0.8805 | **0.9127** | **−0.0278** | **[−0.0414, −0.0144]** |
| A3 TPE + rules | 0.9364 | 0.9270 | 0.9151 | 0.9626 | +0.0115 | [−0.0015, +0.0259] |
| A4 TPE + LLM | 0.9238 | 0.9107 | 0.9088 | 0.9470 | −0.0011 | [−0.0107, +0.0122] |
| A5 TPE + LLM, placebo | 0.9184 | 0.9117 | **0.8766** | 0.9540 | −0.0066 | [−0.0329, +0.0197] |

Intervals are bootstrap intervals of the mean difference, paired by seed (A2E unpaired). With 5 seeds they are descriptive; we claim no significance tests.

<table>
<tr>
<td width="50%"><img src="docs/figures/curves.png" alt="Median best-so-far J"><br><sub><b>Convergence.</b> Median best-so-far J across seeds. Dotted line: first bounds update.</sub></td>
<td width="50%"><img src="docs/figures/landscape.png" alt="All unique syntheses"><br><sub><b>Landscape.</b> All 1,480 unique syntheses against the constrained clock. The best region is over-constrained and partly outside the seed range.</sub></td>
</tr>
</table>

Why the envelope wins: among A2E's 139 over-constrained trials (T ≤ 320 ps, no retiming), medium optimization effort has a median J of 0.908, against 0.930 for high and 0.950 for extreme. Under an unreachable clock, more effort keeps upsizing cells to chase slack it cannot recover.

<p align="center"><img src="docs/figures/bounds.png" alt="Clock-period bounds per seed" width="100%"><br><sub><b>What the proposers did.</b> Clock-period bounds per seed over the five updates (update 0 is the seed range; dotted line: seed floor).</sub></p>

### Stage B: place and route

The best design of every run, routed with the course Innovus flow at its own synthesis clock: once with setup and hold at TT only, once with the flow's TT, SS and FF views (3C). J<sub>B</sub> is normalized to the routed reference of the same campaign. Means over 5 seeds; intervals are differences to A2.

| Arm | J synthesis | J<sub>B</sub> TT | 95% interval | J<sub>B</sub> 3C | 95% interval |
|---|---|---|---|---|---|
| A1 | 0.916 | 0.998 | [−0.092, +0.171] | 1.331 | [−0.276, +0.674] |
| A2 | 0.925 | 0.960 | | 1.141 | |
| A2E | 0.897 | 0.958 | [−0.067, +0.048] | 1.094 | [−0.281, +0.122] |
| A3 | 0.936 | 0.988 | [−0.073, +0.178] | 1.286 | [−0.182, +0.583] |
| **A4** | 0.924 | **0.943** | [−0.041, +0.002] | **1.056** | **[−0.155, −0.015]** |
| A5 | 0.918 | 0.949 | [−0.044, +0.023] | 1.108 | [−0.146, +0.085] |

<p align="center"><img src="docs/figures/stageb.png" alt="Stage B" width="70%"><br><sub><b>After routing.</b> Left: synthesis J against routed J at TT for the 34 tuned designs. Right: cell-area growth from synthesis to routing against the transition limit f.</sub></p>

Cell area grows by 48 to 83% at TT and 84 to 166% with three corners for designs with f ≤ 0.20, against 36 to 59% and 48 to 85% above it. In synthesis the same knob correlated with J at only −0.42. The SS view sets the worst setup slack in 35 of 35 designs, and every LVT cell in the routed designs is a clock buffer.

### More figures

<table>
<tr>
<td width="50%"><img src="docs/figures/sweep.png" alt="Pilot period sweep"><br><sub><b>Pilot sweep.</b> Achieved delay and J against the requested clock at reference efforts. Delay stops improving near 334 ps.</sub></td>
<td width="50%"><img src="docs/figures/knobs.png" alt="Marginal effects"><br><sub><b>Marginal effects</b> inside the seed range from random search (A1, 300 unique trials): median and interquartile range of J.</sub></td>
</tr>
<tr>
<td><img src="docs/figures/volume.png" alt="Bounds volume"><br><sub><b>Bounds volume</b> per run over the five updates, as a fraction of the envelope grid.</sub></td>
<td><img src="docs/figures/wallclock.png" alt="Wall clock"><br><sub><b>Wall clock.</b> Median best-so-far J against hours (sum of synchronous batch times).</sub></td>
</tr>
<tr>
<td><img src="docs/figures/runeq.png" alt="Run equivalence"><br><sub><b>Run equivalence</b> against A2. Dashed: A2's median never reaches that arm's level within 60 trials.</sub></td>
<td></td>
</tr>
</table>

### Slides

<table>
<tr>
<td width="50%"><img src="docs/slides/slide-09.png" alt="Stage A result slide"></td>
<td width="50%"><img src="docs/slides/slide-10.png" alt="Effort slide"></td>
</tr>
<tr>
<td><img src="docs/slides/slide-17.png" alt="Routing slide"></td>
<td><img src="docs/slides/slide-29.png" alt="Arm explorer slide"></td>
</tr>
</table>

The deck is 33 slides with speaker notes, a clickable per-arm explorer and a question board. The interactions work in PowerPoint's slideshow mode; the PDF is a static copy.

## Reproduce every number

Everything in the paper and supplement is generated from `data/` by four scripts. No EDA tools are needed.

```bash
pip install matplotlib
./reproduce.sh          # stats, tables, figures, stageb_results.csv
./reproduce.sh --pdf    # also rebuilds both PDFs (needs pdflatex with IEEEtran)
```

The scripts rewrite `paper/stats*.tex`, `paper/tables/`, `paper/img/` and `paper/stageb_results.csv`. The LaTeX sources contain no hand-typed result: every number is a generated macro or table.

## Repository layout

| Path | Contents |
|---|---|
| `paper/` | LaTeX sources, generated macros and tables, figures, `stageb_results.csv`, and both PDFs |
| `presentation/` | The final talk as PowerPoint and PDF |
| `analysis/` | `analyze.py`, `analyze_extra.py`, `analyze_stageb.py`, `analyze_supp.py`: every number, table and figure |
| `code/stagea.py` | One Genus synthesis per configuration: Tcl and SDC generation, report parsing, the objective |
| `code/tuner.py` | The six arms on Optuna TPE: batches of 4 with constant liar, shared cache, trust region, bounds log |
| `code/rules_provider.py`, `llm_provider.py`, `placebo_provider.py` | The A3, A4 and A5 proposers; `provider_example.py` documents the interface |
| `code/stageb.py` | Selection, place and route, per-view re-timing and harvest of the Stage B designs (`stageb_v1.py` routed the first 19) |
| `data/runs/<arm>_s<seed>/` | `trials.jsonl`: every trial with configuration, status, area, achieved delay, WNS, J and runtime. `bounds_log.jsonl` (A3 to A5): every proposal, the validated bounds and rejected attempts |
| `data/llm_calls_*.jsonl` | Every model call of A4 and A5: system prompt, user message, raw response, latency, tokens |
| `data/logs/` | Console output of the tuning runs and the Stage B campaign |
| `data/stageb/{flow,typ}/` | The two routing campaigns (`flow`: three corners, `typ`: TT only). Per design: configuration, Innovus metrics at import, floorplan, place, CTS and route, a threshold-voltage cell census, and per-view timing |
| `docs/` | Images used on this page |
| `MD5SUMS` | Checksums of every file |

## Re-running the experiments

This needs Cadence Genus and Innovus 21.16, the ASAP7 libraries, the AES RTL and, for Stage B, the course place-and-route flow. With `code/` and the RTL under `~/proj`:

```bash
python tuner.py run --arm A2 --seed 0        # A1, A2, A2E and A3 need no API key
ANTHROPIC_API_KEY=... LLM_PROVIDER_LOG=~/proj/llm_calls_A4_s0.jsonl python tuner.py run --arm A4 --seed 0
python stageb.py select --best-per-run && python stageb.py run && python stageb.py views && python stageb.py harvest
python stageb.py select --root ~/stageb_tt --best-per-run && python stageb.py run --root ~/stageb_tt --views typ
```

Genus is deterministic in this setup, and a restart replays every finished trial and logged proposal from the cache, so no synthesis or model call is repeated. Model calls are not deterministic (the API takes no temperature for this model), which is why every call is logged.

## Limits

- One design (AES-128) and one library (ASAP7 RVT).
- Five seeds per arm. Intervals are descriptive.
- Innovus re-optimizes each netlist toward its own clock, so Stage B compares flows end to end, not netlists in isolation.
- The trust region, the model and the prompt objective were fixed after the proposal and before the first A4 run.

## What is not here

- The course place-and-route flow and design repository, which belong to the course.
- The EDA tools, the ASAP7 libraries and the RTL.
- Genus and Innovus run directories and raw tool logs. The parsed results of every run are in `data/`.
- Any API key.

## Citation

```bibtex
@techreport{kassem2026searchspace,
  title       = {When the Search Space Is the Problem: A Controlled Study of {LLM}-Proposed Bounds for Synthesis-Parameter Tuning},
  author      = {Kassem, Wassim and Chen, Xingcan},
  institution = {Columbia University, Department of Electrical Engineering},
  note        = {Course project report, EECS E6693},
  year        = {2026}
}
```
