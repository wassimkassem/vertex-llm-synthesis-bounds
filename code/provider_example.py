"""Minimal bounds provider, showing the interface tuner.py expects.

A provider is a module with one function:

    propose(summaries, current_bounds, feedback=None) -> dict

summaries       list of the last 10 trial summaries, oldest first. Each is
                {"trial_id", "status" ("ok" | "timing_fail" | "tool_error"), "area",
                 "wns_ps": {"reg2reg", "in2reg", "reg2out", "in2out"},
                 "tns_ps": {...same keys...},
                 "top_violators": [{"kind", "startpoint", "endpoint", "slack_ps"}, ...]}
                Slack is in ps. No objective value and no configuration is ever included.
current_bounds  the bounds in force, in the same form you must return:
                {"clk_period": [lo, hi],            # ps, integers
                 "max_trans_frac": [lo, hi],        # 0.05 .. 0.40, two decimals
                 "GEN_EFF": [...], "MAP_EFF": [...], "OPT_EFF": [...],
                 "retime": [false, true], "auto_ungroup": [...], "LEAK_EFF": [...]}
feedback        None on the first attempt. On a retry, a string naming exactly why the
                previous proposal was rejected.

Return the full bounds object (all eight knobs) plus an optional "rationale" string.
Rules enforced by the harness, whatever the provider returns:
  - numeric intervals must lie inside the envelope and have lo <= hi
  - level lists must be non-empty and a contiguous run of the knob's ordered levels
    (e.g. ["medium", "high"] is valid, ["low", "high"] is not)
  - an invalid proposal is retried up to 3 times with feedback, then the harness
    falls back to the seed bounds; every attempt is logged
The envelope and levels are in tuner.SPACE.

Try it without Genus:
    python tuner.py run --arm A4 --seed 0 --n 24 --mock --provider provider_example
"""


def propose(summaries, current_bounds, feedback=None):
    new = dict(current_bounds)          # identity provider: keep the bounds as they are
    new["rationale"] = "example provider: no change"
    return new
