"""E6693 project - arm A3: rule-based bounds provider (v2 rules, docs/A3_rules_review.md).

Same interface as every provider (see provider_example.py):
    propose(summaries, current_bounds, feedback=None) -> dict

The rules see exactly what the LLM arm sees (run settings + report facts, no objective).
From those facts they compute the quantity the experiment scores, per trial:
    D = clk_period - min over path groups of WNS             achieved delay, ps (spec, Nov 19)
    q = area x D
and act only on evidence inside the current window. Thresholds are frozen below and are the
same for every knob of a type. The provider is deterministic, so feedback is ignored: a
rule-set proposal is always valid by construction (the harness still validates it).

R1  drop a losing end level (ordered knobs). For the lowest and the highest level in the
    knob's current range: if that end has >= 2 valid trials, the other levels in range have
    >= 2, and median q(end) > (1 + DELTA) x median q(rest), the end is a loser. Remove the
    worse loser only (at most one level per knob per update); a range keeps >= 1 level.
R2  move a numeric window toward its better half (clk_period, max_trans_frac). Split the
    valid trials at the median knob value (ties excluded), >= 3 on each side. If the low half
    wins by DELTA, set hi to the 75th percentile of the window's values; if the high half wins,
    set lo to the 25th percentile. Rounded to the knob's grid, never crossing the other bound.
R3  expand at a pushed edge (numeric knobs R2 did not move). If the best-q trial lies within
    EDGE_FRAC of the range width from a bound (or beyond it), and that bound is not at the
    envelope, move the bound outward by EXPAND_FRAC of the envelope width, clamped.
With fewer than MIN_VALID valid trials nothing changes.
"""
from statistics import median

from tuner import SPACE

DELTA = 0.02          # margin a group must win by
MIN_VALID = 6         # valid trials needed before any rule may fire
MIN_END = 2           # R1: trials needed at an end level and in the rest of the range
MIN_HALF = 3          # R2: trials needed on each side of the median
EDGE_FRAC = 0.05      # R3: "near a bound" = within 5% of the current range width
EXPAND_FRAC = 0.10    # R3: expand by 10% of the envelope width
ORDERED = ["GEN_EFF", "MAP_EFF", "OPT_EFF", "LEAK_EFF", "retime", "auto_ungroup"]
NUMERIC = ["clk_period", "max_trans_frac"]


def _grid(k):
    """(scale, envelope_lo, envelope_hi) in grid units: ps for clk_period, hundredths for fractions."""
    s = SPACE[k]
    scale = 100.0 if s["type"] == "pct" else 1.0
    return scale, s["envelope"][0], s["envelope"][1]


def _q(sm):
    """Achieved delay x area, or None if the trial cannot be scored from its report."""
    if sm.get("status") == "tool_error" or sm.get("area") is None:
        return None
    w = [v for v in (sm.get("wns_ps") or {}).values() if isinstance(v, (int, float))]
    if not w:
        return None
    d = sm["settings"]["clk_period"] - min(w)
    return sm["area"] * d


def _pct(vals, p):
    v = sorted(vals)
    x = (len(v) - 1) * p
    i = int(x)
    return v[i] if i + 1 >= len(v) else v[i] + (v[i + 1] - v[i]) * (x - i)


def _same(a, b):
    return type(a) is type(b) and a == b


def propose(summaries, current_bounds, feedback=None):
    new = {k: list(v) for k, v in current_bounds.items() if k != "rationale"}
    valid = [(s, _q(s)) for s in summaries]
    valid = [(s, q) for s, q in valid if q is not None]
    if len(valid) < MIN_VALID:
        new["rationale"] = f"no change: {len(valid)} valid trials < {MIN_VALID}"
        return new
    notes = []

    # R1 - ordered knobs
    for k in ORDERED:
        rng = new[k]
        if len(rng) < 2:
            continue
        inr = [(s["settings"][k], q) for s, q in valid if any(_same(s["settings"][k], x) for x in rng)]
        losers = []
        for end in (rng[0], rng[-1]):
            qe = [q for v, q in inr if _same(v, end)]
            qr = [q for v, q in inr if not _same(v, end)]
            if len(qe) >= MIN_END and len(qr) >= MIN_END:
                me, mr = median(qe), median(qr)
                if me > (1 + DELTA) * mr:
                    losers.append((me / mr, end, me, mr))
        if losers:
            ratio, end, me, mr = max(losers, key=lambda t: t[0])
            new[k] = [x for x in rng if not _same(x, end)]
            notes.append(f"R1 {k}: drop {end} (median q {me:.0f} vs {mr:.0f}, x{ratio:.3f})")

    # R2 / R3 - numeric knobs, in grid units
    best = min(valid, key=lambda t: t[1])[0]
    for k in NUMERIC:
        scale, elo, ehi = _grid(k)
        lo, hi = (int(round(x * scale)) for x in new[k])
        vals = [(int(round(s["settings"][k] * scale)), q) for s, q in valid]
        m = median(v for v, _ in vals)
        low = [q for v, q in vals if v < m]
        high = [q for v, q in vals if v > m]
        moved = False
        if len(low) >= MIN_HALF and len(high) >= MIN_HALF:
            ml, mh = median(low), median(high)
            xs = [v for v, _ in vals]
            if ml < (1 - DELTA) * mh:
                nh = max(lo, min(ehi, int(round(_pct(xs, 0.75)))))
                if nh != hi:
                    notes.append(f"R2 {k}: low half wins (median q {ml:.0f} vs {mh:.0f}), hi {hi / scale:g} -> {nh / scale:g}")
                    hi, moved = nh, True
            elif mh < (1 - DELTA) * ml:
                nl = min(hi, max(elo, int(round(_pct(xs, 0.25)))))
                if nl != lo:
                    notes.append(f"R2 {k}: high half wins (median q {mh:.0f} vs {ml:.0f}), lo {lo / scale:g} -> {nl / scale:g}")
                    lo, moved = nl, True
        if not moved:
            b = int(round(best["settings"][k] * scale))
            width, step = hi - lo, max(1, int(round(EXPAND_FRAC * (ehi - elo))))
            if b - lo <= EDGE_FRAC * width and lo > elo:
                nl = max(elo, lo - step)
                notes.append(f"R3 {k}: best trial at {b / scale:g} pushes lo, {lo / scale:g} -> {nl / scale:g}")
                lo = nl
            elif hi - b <= EDGE_FRAC * width and hi < ehi:
                nh = min(ehi, hi + step)
                notes.append(f"R3 {k}: best trial at {b / scale:g} pushes hi, {hi / scale:g} -> {nh / scale:g}")
                hi = nh
        new[k] = [lo, hi] if scale == 1.0 else [lo / scale, hi / scale]

    new["rationale"] = "; ".join(notes) if notes else f"no rule fired ({len(valid)} valid trials)"
    return new
