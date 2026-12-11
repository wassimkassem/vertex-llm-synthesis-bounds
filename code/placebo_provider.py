"""E6693 project - arm A5: shuffled-report placebo for the LLM arm (design: Xingcan Chen).

Identical to A4 (same model, prompt and harness) except for one thing: at each update the
model sees ANOTHER A4 seed's report window from the same update index, while the receiving
run keeps its own current bounds. If A4's advantage comes from reading its own reports, A5
should lose it; if A5 matches A4, the model is not using report content.

Donor mapping is frozen before any A5 run and has no self-pairs: donor(s) = (s + 1) mod 5.
Donor windows come from the A4 call logs (llm_calls_A4_s<donor>.jsonl): the first call of each
update (feedback is None). Updates fire after the same trial counts in every seed (12, 20, 32,
40, 52), so the donor window is matched by the trial_id of the last summary. A missing donor
window aborts the run (ConnectionError) instead of silently falling back.
"""
import json
import os
from pathlib import Path

import llm_provider

N_A4_SEEDS = 5


def donor_of(seed):
    return (seed + 1) % N_A4_SEEDS


def _donor_window(donor, last_trial_id):
    d = Path(os.environ.get("A5_DONOR_DIR", Path.home() / "proj"))
    f = d / f"llm_calls_A4_s{donor}.jsonl"
    if not f.exists():
        raise ConnectionError(f"A5: donor log {f} not found")
    for line in f.read_text().splitlines():
        rec = json.loads(line)
        if rec.get("feedback") is not None:
            continue
        summ = json.loads(rec["prompt"])["summaries"]
        if summ and summ[-1]["trial_id"] == last_trial_id:
            return summ
    raise ConnectionError(f"A5: no donor window ending at trial {last_trial_id} in {f}")


def propose(summaries, current_bounds, feedback=None):
    seed = int(os.environ["TUNER_SEED"])
    donor = donor_of(seed)
    last = summaries[-1]["trial_id"]
    window = _donor_window(donor, last)
    out = llm_provider.propose(window, current_bounds, feedback)
    out["rationale"] = (f"[A5 placebo: reports from A4_s{donor}, trials "
                        f"{window[0]['trial_id']}-{window[-1]['trial_id']}] " + (out.get("rationale") or ""))
    return out
