#!/usr/bin/env python3
"""E6693 project - search arms on top of stagea.run_trial.

Arms (all share the space, objective, seeds, cache and budget):
  A1  random search                  (Optuna RandomSampler)
  A2  TPE, static bounds             (Optuna TPESampler)        <- numeric control
  A2E TPE over the whole envelope    (same sampler, static)     <- space-size control
  A3  TPE + rule-based bounds        (module rules_provider)
  A4  TPE + LLM-proposed bounds      (module llm_provider)
  A5  A4 fed another seed's reports  (module placebo_provider; placebo control)

A bounds provider is any module exposing
    propose(summaries, current_bounds, feedback=None) -> dict
where `summaries` are the last K trial summaries (run settings + report facts, no objective),
`current_bounds` is the bounds object below, and the return value is a new bounds
object (plus an optional free-text "rationale"). The harness, not the provider,
enforces the envelope.

Bounds object (external form):
  {"clk_period": [lo, hi], "max_trans_frac": [lo, hi],
   "GEN_EFF": ["medium", "high"], "MAP_EFF": [...], "OPT_EFF": [...],
   "retime": [false, true], "auto_ungroup": [...], "LEAK_EFF": [...]}
Ordered knobs must be a contiguous run of their levels.

Commands:
  python tuner.py selftest                      # no Genus: checks Optuna behaviour + replay
  python tuner.py smoke                         # 8 real Genus trials, arm A2, seed 0
  python tuner.py run --arm A2 --seed 0 [--n 60] [--mock] [--provider MODULE]
  python tuner.py status
"""
import argparse, hashlib, importlib, json, os, shutil, socket, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import optuna

import stagea

optuna.logging.set_verbosity(optuna.logging.WARNING)
warnings.filterwarnings("ignore", message=".*constant_liar.*")

PROJ = Path.home() / "proj"

# ----------------------------------------------------------------------------
# Experiment constants. FROZEN must be True before any production run; it is
# set only after the pilot data has fixed the reference and the ranges.
# ----------------------------------------------------------------------------
FROZEN = True          # frozen 2026-11-18 from pilot 2 (SDC v2, 13 trials)
A0 = 1251.84           # cell area of the reference config (pilot2/ref)
T0 = 380.0             # achieved delay of the reference config, ps (pilot2/ref)
J_FAIL = 10.0          # objective for a tool error
WORKERS = 4            # synchronous batch size = concurrent Genus runs
K = 10                 # bounds are re-proposed every K completed trials
N_STARTUP = 10         # TPE startup trials
MAX_RETRIES = 3        # provider retries before the deterministic fallback
SHRINK_CAP = 0.25      # an accepted proposal keeps >= 25% of the current volume (trust region, A3 and A4 alike)
N_DEFAULT = 60

# Every knob is an integer grid internally:
#   int  - the value itself (clk_period in ps)
#   pct  - hundredths (max_trans_frac 0.10 -> 10)
#   ord  - index into `levels` (ordered)
TRIAL_TIMEOUT_S = 7200 # a run past this is a failure (J_FAIL); pilot max was 1770 s
SPACE = {   # frozen from pilot 2: seed = closure period +/- ~20%; the reference config is inside it
    "clk_period":     {"type": "int", "envelope": [240, 600], "seed": [300, 460]},
    "max_trans_frac": {"type": "pct", "envelope": [5, 40],    "seed": [10, 30]},
    "GEN_EFF":      {"type": "ord", "levels": ["low", "medium", "high"],            "seed": ["medium", "high"]},
    "MAP_EFF":      {"type": "ord", "levels": ["low", "medium", "high"],            "seed": ["medium", "high"]},
    "OPT_EFF":      {"type": "ord", "levels": ["low", "medium", "high", "extreme"], "seed": ["high", "extreme"]},
    "retime":       {"type": "ord", "levels": [False, True],                        "seed": [False, True]},
    "auto_ungroup": {"type": "ord", "levels": ["none", "both"],                     "seed": ["none", "both"]},
    "LEAK_EFF":     {"type": "ord", "levels": ["none", "low", "medium", "high"],    "seed": ["none", "low"]},
}
KNOBS = list(SPACE)
ARMS = {"A1": ("random", None), "A2": ("tpe", None), "A2E": ("tpe", None),
        "A3": ("tpe", "rules_provider"), "A4": ("tpe", "llm_provider"),
        "A5": ("tpe", "placebo_provider")}


# ----------------------------------------------------------------------------
# Bounds: internal form is {knob: (lo_int, hi_int)}
# ----------------------------------------------------------------------------
def _env(k):
    s = SPACE[k]
    return (0, len(s["levels"]) - 1) if s["type"] == "ord" else tuple(s["envelope"])


def _seed(k):
    s = SPACE[k]
    if s["type"] == "ord":
        idx = [s["levels"].index(v) for v in s["seed"]]
        return (min(idx), max(idx))
    return tuple(s["seed"])


def seed_bounds():
    return {k: _seed(k) for k in KNOBS}


def to_external(b):
    out = {}
    for k in KNOBS:
        lo, hi = b[k]
        t = SPACE[k]["type"]
        if t == "int":
            out[k] = [lo, hi]
        elif t == "pct":
            out[k] = [lo / 100.0, hi / 100.0]
        else:
            out[k] = SPACE[k]["levels"][lo:hi + 1]
    return out


def volume(b):
    """Fraction of the envelope's grid points that the bounds still allow."""
    v = 1.0
    for k in KNOBS:
        lo, hi = b[k]; elo, ehi = _env(k)
        v *= (hi - lo + 1) / (ehi - elo + 1)
    return v


def damp(cur, prop, cap=SHRINK_CAP):
    """Trust region on bound updates. If a proposal keeps less than `cap` of the current
    volume, move every bound only part of the way: the largest t in {1.00, 0.99, ..., 0}
    such that blend(t) keeps >= cap of the current volume, where blend(t) interpolates
    each knob's [lo, hi] (grid indices, rounded) from cur (t=0) to prop (t=1).
    Rounding is monotone, so blended ranges stay valid and contiguous. Returns (bounds, t)."""
    floor = cap * volume(cur)
    if volume(prop) >= floor:
        return prop, 1.0
    for i in range(100, -1, -1):
        t = i / 100.0
        b = {k: (int(round(cur[k][0] + t * (prop[k][0] - cur[k][0]))),
                 int(round(cur[k][1] + t * (prop[k][1] - cur[k][1])))) for k in KNOBS}
        if volume(b) >= floor:
            return b, t
    return dict(cur), 0.0


def validate_bounds(raw):
    """External bounds object -> (internal bounds, []) or (None, [errors])."""
    errs, out = [], {}
    if not isinstance(raw, dict):
        return None, ["proposal is not a JSON object"]
    for k in KNOBS:
        s = SPACE[k]
        if k not in raw:
            errs.append(f"{k}: missing"); continue
        v = raw[k]
        if not isinstance(v, (list, tuple)) or len(v) == 0:
            errs.append(f"{k}: must be a non-empty list"); continue
        if s["type"] in ("int", "pct"):
            if len(v) != 2 or not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v):
                errs.append(f"{k}: must be [lo, hi] numbers"); continue
            scale = 100.0 if s["type"] == "pct" else 1.0
            lo, hi = int(round(v[0] * scale)), int(round(v[1] * scale))
            elo, ehi = s["envelope"]
            if lo > hi:
                errs.append(f"{k}: lo > hi")
            elif lo < elo or hi > ehi:
                errs.append(f"{k}: [{v[0]}, {v[1]}] leaves the envelope "
                            f"[{elo / scale:g}, {ehi / scale:g}]")
            else:
                out[k] = (lo, hi)
        else:
            lv = s["levels"]
            bad = [x for x in v if not any(x is y or (type(x) is type(y) and x == y) for y in lv)]
            if bad:
                errs.append(f"{k}: unknown level(s) {bad}; allowed {lv}"); continue
            idx = sorted({next(i for i, y in enumerate(lv) if type(x) is type(y) and x == y) for x in v})
            if idx != list(range(idx[0], idx[-1] + 1)):
                errs.append(f"{k}: levels must be a contiguous run of {lv}")
            else:
                out[k] = (idx[0], idx[-1])
    return (out, []) if not errs else (None, errs)


# ----------------------------------------------------------------------------
# Configurations, cache and evaluation
# ----------------------------------------------------------------------------
def to_config(x):
    """Internal integer point -> the config dict stagea.run_trial expects."""
    cfg = {}
    for k in KNOBS:
        t = SPACE[k]["type"]
        if t == "int":
            cfg[k] = float(x[k])
        elif t == "pct":
            cfg[k] = round(x[k] / 100.0, 2)
        else:
            cfg[k] = SPACE[k]["levels"][x[k]]
    return cfg


def cfg_hash(cfg):
    key = {"cfg": cfg, "sdc": getattr(stagea, "SDC_VERSION", None)}
    return hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:12]


def objective(res):
    if res["status"] == "tool_error" or res.get("area") is None or res.get("d_eff_ps") is None:
        return J_FAIL
    return (res["area"] / A0) * (res["d_eff_ps"] / T0)


def _mock_trial(name, cfg):
    """Deterministic stand-in for Genus, for tests and provider development."""
    h = int(hashlib.sha1(json.dumps(cfg, sort_keys=True).encode()).hexdigest(), 16)
    noise = (h % 1000) / 1000.0
    eff = (["low", "medium", "high"].index(cfg["GEN_EFF"]) + ["low", "medium", "high"].index(cfg["MAP_EFF"])
           + ["low", "medium", "high", "extreme"].index(cfg["OPT_EFF"]))
    T = cfg["clk_period"]
    path = 345.0 - 3.0 * eff + 14.0 * noise + (8.0 if cfg["retime"] else 0.0)
    d = max(path, T) if T >= path else path + 0.15 * (path - T) * noise
    area = 1150.0 + 9000.0 / max(T, 150.0) * 4.0 + 12.0 * eff + 25.0 * noise \
        + (60.0 if cfg["retime"] else 0.0) + (15.0 if cfg["auto_ungroup"] == "none" else 0.0)
    wns = T - d
    fam = ["u0_w_reg[3][27]/SI", "sa00_reg[1]/D", "text_out_reg[5]/D"][h % 3]
    return {"name": name, "config": cfg, "status": "ok" if wns >= 0 else "timing_fail",
            "area": round(area, 3), "wns_all_ps": round(wns, 1), "tns_all_ps": round(min(wns, 0) * 40, 1),
            "wns_ps": {"reg2reg": round(wns, 1), "in2reg": 150.0, "reg2out": 220.0, "in2out": None},
            "tns_ps": {"reg2reg": round(min(wns, 0) * 40, 1), "in2reg": 0.0, "reg2out": 0.0, "in2out": None},
            "d_eff_ps": round(d, 1), "cells": 14000 + int(100 * eff),
            "top_paths": [{"slack_ps": round(wns, 1), "met": wns >= 0, "kind": "reg2reg",
                           "startpoint": "u0_w_reg[3][16]/CLK", "endpoint": fam}],
            "wall_s": round(300 + 900 * noise + (900 if cfg["retime"] else 0), 1),
            "error": None, "mock": True}


class Evaluator:
    """Config-addressed cache. Identical configs are synthesized once, across all
    arms and seeds (Genus is deterministic); each arm is still charged the
    recorded runtime."""

    def __init__(self, root: Path, mock: bool):
        self.root, self.mock = root, mock
        root.mkdir(parents=True, exist_ok=True)

    def __call__(self, cfg):
        h = cfg_hash(cfg)
        rf = self.root / h / "result.json"
        lock = self.root / (h + ".lock")
        t0 = time.time()
        while True:
            # A result is final only once its owner has released the lock: the owner may
            # still be writing it, or about to retry a tool error.
            if rf.exists() and not lock.exists():
                return self._read(rf), True
            try:
                os.mkdir(lock)
                break                                    # we own this config
            except FileExistsError:
                if self._abandoned(lock):                # owner died on this host: take over
                    shutil.rmtree(lock, ignore_errors=True)
                    continue
                if time.time() - t0 > 3 * stagea.TIMEOUT_S:
                    raise RuntimeError(f"stale lock {lock}; remove it and restart")
                time.sleep(2)
        try:
            (lock / "owner").write_text(f"{socket.gethostname()} {os.getpid()}")
            if rf.exists():                              # finished by another owner just before us
                return self._read(rf), True
            res = self._run(h, cfg)
            if res["status"] == "tool_error" and res.get("error") != "timeout":   # one retry: transient faults
                rf.unlink(missing_ok=True)
                res = self._run(h, cfg)
                res["retried"] = True
                self._write(rf, res)
            return res, False
        finally:
            shutil.rmtree(lock, ignore_errors=True)

    @staticmethod
    def _write(rf, res):                                 # atomic: readers never see a partial file
        tmp = rf.with_suffix(".tmp")
        tmp.write_text(json.dumps(res, indent=1))
        os.replace(tmp, rf)

    @staticmethod
    def _read(rf):
        for _ in range(10):                              # tolerate a file still landing on NFS
            try:
                return json.loads(rf.read_text())
            except (json.JSONDecodeError, OSError):
                time.sleep(0.5)
        return json.loads(rf.read_text())

    @staticmethod
    def _abandoned(lock):
        """True if the lock was taken by a process on this host that no longer exists."""
        try:
            host, pid = (lock / "owner").read_text().split()
        except (OSError, ValueError):
            return False                             # owner file not written yet
        if host != socket.gethostname() or int(pid) == os.getpid():
            return False
        try:
            os.kill(int(pid), 0)
            return False
        except ProcessLookupError:
            return True
        except PermissionError:
            return False

    def _run(self, h, cfg):
        if self.mock:
            d = self.root / h
            d.mkdir(parents=True, exist_ok=True)
            res = _mock_trial(h, cfg)
            self._write(d / "result.json", res)
            return res
        stagea.TRIALS = self.root
        stagea.TIMEOUT_S = TRIAL_TIMEOUT_S
        return stagea.run_trial(h, cfg)


def summary(i, res):
    """What a bounds provider may see: the settings the run was launched with and the
    facts its reports state. No objective value and no ranking. (Pilot finding: slack
    cannot be interpreted without the clock period it was measured against.)"""
    viol = [p for p in res.get("top_paths", []) if not p.get("met", True)]
    return {"trial_id": i, "status": res["status"], "settings": dict(res["config"]),
            "runtime_s": res.get("wall_s"), "area": res.get("area"),
            "wns_ps": res.get("wns_ps", {}), "tns_ps": res.get("tns_ps", {}),
            "top_violators": [{"kind": p["kind"], "startpoint": p["startpoint"],
                               "endpoint": p["endpoint"], "slack_ps": p["slack_ps"]}
                              for p in viol[:5]]}


# ----------------------------------------------------------------------------
# One arm-seed run. Deterministic given (arm, seed, space): a restart replays
# from the cache and from bounds_log.jsonl, so nothing is ever re-synthesized
# and no provider call is ever repeated.
# ----------------------------------------------------------------------------
def run_arm(arm, seed, n, root: Path, mock=False, provider_module=None, provider=None):
    kind, default_mod = ARMS[arm]
    mod = provider_module or default_mod
    os.environ["TUNER_ARM"], os.environ["TUNER_SEED"] = arm, str(seed)   # read by placebo_provider
    if provider is None and mod:
        provider = importlib.import_module(mod).propose
    out = root / f"{arm}_s{seed}"
    out.mkdir(parents=True, exist_ok=True)
    meta = {"arm": arm, "seed": seed, "n": n, "space": SPACE, "A0": A0, "T0": T0, "K": K,
            "workers": WORKERS, "n_startup": N_STARTUP, "frozen": FROZEN, "mock": mock,
            "timeout_s": TRIAL_TIMEOUT_S,
            "optuna": optuna.__version__, "sdc_version": getattr(stagea, "SDC_VERSION", None),
            "provider": mod}
    if mod or provider:
        meta["shrink_cap"] = SHRINK_CAP
    mf = out / "meta.json"
    if mf.exists():
        old = json.loads(mf.read_text())
        diff = [k for k in meta if k != "n" and json.dumps(old.get(k), sort_keys=True) != json.dumps(meta[k], sort_keys=True)]
        if diff:
            sys.exit(f"{out}: existing run was made with different settings {diff}; use a new root")
    mf.write_text(json.dumps(meta, indent=1))

    blog_f = out / "bounds_log.jsonl"
    replay = {}
    if blog_f.exists():
        for line in blog_f.read_text().splitlines():
            e = json.loads(line); replay[e["update"]] = e

    sampler = (optuna.samplers.RandomSampler(seed=seed) if kind == "random" else
               optuna.samplers.TPESampler(seed=seed, n_startup_trials=N_STARTUP, constant_liar=True))
    study = optuna.create_study(direction="minimize", sampler=sampler)
    ev = Evaluator(root / "cache", mock)
    start = {k: _env(k) for k in KNOBS} if arm == "A2E" else seed_bounds()
    bounds, version, update_idx, next_update = start, 0, 0, K
    rows, best, cum_cpu, cum_wall = [], float("inf"), 0.0, 0.0
    tf = out / "trials.jsonl"
    tf.write_text("")

    while len(rows) < n:
        b = min(WORKERS, n - len(rows))
        trials = [study.ask() for _ in range(b)]
        xs = [{k: t.suggest_int(k, *bounds[k]) for k in KNOBS} for t in trials]
        cfgs = [to_config(x) for x in xs]
        with ThreadPoolExecutor(max_workers=b) as ex:
            results = list(ex.map(ev, cfgs))
        batch_wall = max(r["wall_s"] for r, _ in results)
        cum_wall += batch_wall
        for t, x, cfg, (res, hit) in zip(trials, xs, cfgs, results):
            j = objective(res)
            study.tell(t, j)
            best = min(best, j)
            cum_cpu += res["wall_s"]
            row = {"i": len(rows), "arm": arm, "seed": seed, "hash": cfg_hash(cfg), "config": cfg,
                   "status": res["status"], "J": j, "best_J": best, "area": res.get("area"),
                   "d_eff_ps": res.get("d_eff_ps"), "wns_all_ps": res.get("wns_all_ps"),
                   "wall_s": res["wall_s"], "cache_hit": hit, "bounds_version": version,
                   "cum_cpu_s": round(cum_cpu, 1), "cum_wall_s": round(cum_wall, 1)}
            rows.append(row)
            with tf.open("a") as f:
                f.write(json.dumps(row) + "\n")
        print(f"[{arm} s{seed}] {len(rows):3d}/{n}  best J = {best:.4f}  "
              f"batch {batch_wall:.0f} s  vol {volume(bounds):.4f}", flush=True)

        if provider and len(rows) >= next_update and len(rows) < n:
            next_update += K
            update_idx += 1
            if update_idx in replay:                              # never call a provider twice
                e = replay[update_idx]
                entry = dict(e, source="replay")
            else:
                last = [summary(r["i"], ev(r["config"])[0]) for r in rows[-K:]]
                attempts, feedback, accepted, t0 = [], None, None, time.time()
                for a in range(1 + MAX_RETRIES):
                    try:
                        raw = provider(last, to_external(bounds), feedback)
                        nb, errs = validate_bounds(raw)
                    except ConnectionError:
                        # Resume this update after the API recovers.
                        raise
                    except Exception as ex:                       # a provider crash is an invalid proposal
                        raw, nb, errs = None, None, [f"provider raised {type(ex).__name__}: {ex}"]
                    attempts.append({"raw": raw, "errors": errs})
                    if nb is not None:
                        accepted = nb; break
                    feedback = "; ".join(errs)
                src = "proposal" if accepted is not None else "fallback"
                proposed, damp_t = accepted, None
                if accepted is None:
                    accepted = seed_bounds()
                else:
                    accepted, damp_t = damp(bounds, accepted)
                entry = {"update": update_idx, "after_trials": len(rows), "source": src,
                         "attempts": attempts, "n_rejected": sum(1 for a in attempts if a["errors"]),
                         "latency_s": round(time.time() - t0, 2),
                         "bounds": {k: list(v) for k, v in accepted.items()},
                         "proposed": {k: list(v) for k, v in proposed.items()} if proposed else None,
                         "damp_t": damp_t,
                         "external": to_external(accepted), "volume": volume(accepted),
                         "rationale": (attempts[-1]["raw"] or {}).get("rationale") if src == "proposal" else None}
                with blog_f.open("a") as f:
                    f.write(json.dumps(entry) + "\n")
            bounds = {k: tuple(v) for k, v in entry["bounds"].items()}
            version = update_idx
            cum_wall += entry.get("latency_s", 0.0)
            print(f"[{arm} s{seed}] bounds v{version} ({entry['source']}), "
                  f"volume {entry['volume']:.4f}", flush=True)
    return rows


# ----------------------------------------------------------------------------
# Self-test: exercises the real Optuna on this machine, without Genus.
# ----------------------------------------------------------------------------
def selftest():
    import tempfile
    tmp = Path(tempfile.mkdtemp(prefix="tuner_selftest_"))
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {'PASS' if cond else 'FAIL'}  {name}")

    try:
        # 1. validator
        good = to_external(seed_bounds())
        check("seed bounds validate", validate_bounds(good)[0] == seed_bounds())
        bad = dict(good, clk_period=[100, 300]);          check("envelope breach rejected", validate_bounds(bad)[0] is None)
        bad = dict(good, OPT_EFF=["low", "high"]);        check("non-contiguous levels rejected", validate_bounds(bad)[0] is None)
        bad = dict(good, GEN_EFF=[]);                     check("empty subset rejected", validate_bounds(bad)[0] is None)
        bad = dict(good, clk_period=[400, 300]);          check("inverted interval rejected", validate_bounds(bad)[0] is None)
        bad = {k: v for k, v in good.items() if k != "retime"}; check("missing knob rejected", validate_bounds(bad)[0] is None)
        bad = dict(good, retime=[1]);                     check("wrong type for boolean rejected", validate_bounds(bad)[0] is None)
        env = {k: _env(k) for k in KNOBS}
        check("envelope volume is 1", abs(volume(env) - 1.0) < 1e-12)
        check("round trip external<->internal", validate_bounds(to_external(env))[0] == env)

        # 2. A1 and A2 run, stay inside seed bounds, best-so-far is monotone
        for arm in ("A1", "A2"):
            rows = run_arm(arm, 0, 24, tmp / "t1", mock=True)
            sb = seed_bounds()
            inside = all(validate_bounds({k: ([r["config"][k]] * 2 if SPACE[k]["type"] != "ord" else [r["config"][k]])
                                          for k in KNOBS})[0] is not None for r in rows)
            in_seed = all(sb["clk_period"][0] <= r["config"]["clk_period"] <= sb["clk_period"][1] for r in rows)
            mono = all(rows[i]["best_J"] <= rows[i - 1]["best_J"] for i in range(1, len(rows)))
            check(f"{arm}: 24 trials, inside bounds, best-so-far monotone", len(rows) == 24 and inside and in_seed and mono)

        rows = run_arm("A2E", 0, 24, tmp / "t1", mock=True)
        sb = seed_bounds()
        check("A2E searches the whole envelope, beyond the seed range",
              any(not (sb["clk_period"][0] <= r["config"]["clk_period"] <= sb["clk_period"][1]) for r in rows)
              and all(_env("clk_period")[0] <= r["config"]["clk_period"] <= _env("clk_period")[1] for r in rows)
              and any(r["config"]["OPT_EFF"] in ("low", "medium") for r in rows))

        # 3. deterministic replay: same seed, fresh root -> identical trajectory
        r1 = run_arm("A2", 3, 24, tmp / "t2", mock=True)
        r2 = run_arm("A2", 3, 24, tmp / "t3", mock=True)
        check("A2 trajectory is deterministic for a fixed seed", [r["hash"] for r in r1] == [r["hash"] for r in r2])
        r3 = run_arm("A2", 3, 24, tmp / "t2", mock=True)          # restart on the same root
        check("restart replays entirely from cache", all(r["cache_hit"] for r in r3)
              and [r["J"] for r in r3] == [r["J"] for r in r1])

        # 4. shared startup: A2 and a bounded arm with the same seed agree until the first update
        calls = []

        def shrink(summaries, cur, feedback=None):
            calls.append((len(summaries), feedback))
            nb = dict(cur)
            lo, hi = cur["clk_period"]
            nb["clk_period"] = [max(SPACE["clk_period"]["envelope"][0], lo - 40), hi - 40]   # expands below the seed range
            nb["OPT_EFF"] = ["extreme"]                           # fixes a knob
            nb["rationale"] = "selftest"
            return nb

        r4 = run_arm("A3", 3, 36, tmp / "t4", mock=True, provider=shrink)
        check("bounded arm shares the first 12 trials with A2", [r["hash"] for r in r4[:12]] == [r["hash"] for r in r1[:12]])
        check("provider saw K summaries and no feedback", calls and all(c == (K, None) for c in calls))
        log = [json.loads(l) for l in (tmp / "t4" / "A3_s3" / "bounds_log.jsonl").read_text().splitlines()]
        check("updates at 12, 20, 32 completed trials", [e["after_trials"] for e in log] == [12, 20, 32])
        after = [r for r in r4 if r["bounds_version"] >= 1]
        check("trials obey the new bounds (fixed knob, moved range)",
              all(r["config"]["OPT_EFF"] == "extreme" for r in after)
              and all(r["config"]["clk_period"] <= 420 for r in after)
              and any(r["config"]["clk_period"] < 300 for r in after))
        sm = summary(0, _mock_trial("x", r4[0]["config"]))
        check("summaries carry settings and report facts, never the objective",
              set(sm) == {"trial_id", "status", "settings", "runtime_s", "area", "wns_ps", "tns_ps", "top_violators"}
              and sm["settings"] == r4[0]["config"] and not {"J", "best_J", "d_eff_ps"} & set(sm))
        n_calls = len(calls)
        r5 = run_arm("A3", 3, 36, tmp / "t4", mock=True, provider=shrink)
        check("restart reuses logged proposals without calling the provider", len(calls) == n_calls
              and [r["hash"] for r in r5] == [r["hash"] for r in r4])

        # 4b. trust region: a collapsing proposal keeps >= SHRINK_CAP of the current volume
        sb = seed_bounds()
        point = {k: (sb[k][0], sb[k][0]) for k in KNOBS}
        db, dt = damp(sb, point)
        check("damp keeps >= SHRINK_CAP of the volume and moves part way",
              volume(db) >= SHRINK_CAP * volume(sb) - 1e-15 and volume(db) < volume(sb) and 0 < dt < 1
              and validate_bounds(to_external(db))[0] == db)
        wide = {k: _env(k) for k in KNOBS}
        check("damp leaves expansions and mild cuts untouched", damp(sb, wide) == (wide, 1.0)
              and damp(sb, dict(sb, OPT_EFF=(3, 3)))[1] == 1.0)

        # 4c. A3 rules provider (v2 rules) on hand-built windows
        import rules_provider as rp
        cur = to_external(sb)

        def sm(i, T, area, wns, **kv):
            st = dict(to_config({k: _seed(k)[0] for k in KNOBS}), clk_period=float(T), **kv)
            return {"trial_id": i, "status": "ok" if wns >= 0 else "timing_fail", "settings": st,
                    "runtime_s": 100.0, "area": area, "wns_ps": {"reg2reg": wns, "in2reg": 150.0},
                    "tns_ps": {}, "top_violators": []}

        few = [sm(i, 300 + 10 * i, 1200, 0.0) for i in range(5)]
        check("A3: fewer than 6 valid trials -> no change",
              {k: v for k, v in rp.propose(few, cur).items() if k != "rationale"} == cur)
        # clk low half clearly better (same area, delay = T) -> R2 lowers hi
        w2 = [sm(i, T, 1200, 0.0) for i, T in enumerate([300, 310, 320, 330, 340, 400, 420, 440, 450, 460])]
        o2 = rp.propose(w2, cur)
        check("A3 R2: low clk half wins -> hi moves to the 75th percentile",
              o2["clk_period"][0] == 300 and o2["clk_period"][1] == 435 and "R2 clk_period" in o2["rationale"])
        # flat q, best trial at the floor -> R3 expands lo by 10% of the envelope (36 ps)
        w3 = [sm(i, T, 1200 * 380 / T, 0.0) for i, T in enumerate([300, 330, 350, 370, 390, 400, 420, 430, 440, 460])]
        w3[0]["area"] -= 5
        o3 = rp.propose(w3, cur)
        check("A3 R3: best trial at the floor -> lo expands by 36 ps",
              o3["clk_period"] == [264, 460] and "R3 clk_period" in o3["rationale"])
        # OPT_EFF=high trials 10% worse -> R1 drops 'high'
        w1 = [sm(i, 380, 1200 * (1.1 if i % 2 else 1.0), 0.0, OPT_EFF="high" if i % 2 else "extreme")
              for i in range(10)]
        o1 = rp.propose(w1, cur)
        check("A3 R1: losing end level dropped, one level per knob",
              o1["OPT_EFF"] == ["extreme"] and "R1 OPT_EFF" in o1["rationale"])
        check("A3 proposals always pass harness validation",
              all(validate_bounds(o)[0] is not None for o in (o1, o2, o3)))
        r6 = run_arm("A3", 1, 40, tmp / "t8", mock=True)
        log = [json.loads(l) for l in (tmp / "t8" / "A3_s1" / "bounds_log.jsonl").read_text().splitlines()]
        vols = [volume(seed_bounds())] + [e["volume"] for e in log]
        check("A3 mock run: every update is a valid proposal and respects the trust region",
              len(r6) == 40 and log and all(e["source"] == "proposal" and e["n_rejected"] == 0 for e in log)
              and all(vols[i + 1] >= SHRINK_CAP * vols[i] - 1e-15 for i in range(len(log))))

        # 4d. A5 placebo: the LLM call receives the donor seed's window, matched by update index
        import placebo_provider as pp, llm_provider as lp
        got = []
        real = lp.propose
        lp.propose = lambda s_, b_, f_=None: (got.append([x["trial_id"] for x in s_]) or dict(b_, rationale="ok"))
        try:
            ddir = tmp / "donor"; ddir.mkdir()
            own = [sm(i, 300 + i, 1200, 0.0) for i in range(2, 12)]
            don = [dict(sm(i, 400 + i, 1100, 0.0), trial_id=i) for i in range(2, 12)]
            rec = {"feedback": None, "prompt": json.dumps({"summaries": don})}
            (ddir / "llm_calls_A4_s4.jsonl").write_text(json.dumps(dict(rec, feedback="retry")) + "\n" + json.dumps(rec) + "\n")
            os.environ["A5_DONOR_DIR"], os.environ["TUNER_SEED"] = str(ddir), "3"
            o5 = pp.propose(own, cur)
            check("A5: donor(3) = 4, window matched by update index, own bounds kept, donor logged",
                  pp.donor_of(3) == 4 and got == [list(range(2, 12))] and got and o5["rationale"].startswith("[A5 placebo: reports from A4_s4")
                  and {k: v for k, v in o5.items() if k != "rationale"} == cur
                  and all(pp.donor_of(s) != s for s in range(5)))
            try:
                pp.propose([dict(x, trial_id=x["trial_id"] + 8) for x in own], cur); missing = False
            except ConnectionError:
                missing = True
            check("A5: a missing donor window aborts instead of falling back", missing)
        finally:
            lp.propose = real
            os.environ.pop("A5_DONOR_DIR", None)

        # 5. invalid proposals: retries with feedback, then deterministic fallback
        seen = []

        def always_bad(summaries, cur, feedback=None):
            seen.append(feedback)
            return dict(cur, clk_period=[10, 20])

        run_arm("A4", 1, 16, tmp / "t5", mock=True, provider=always_bad)
        e = json.loads((tmp / "t5" / "A4_s1" / "bounds_log.jsonl").read_text().splitlines()[0])
        check("4 attempts then fallback to seed bounds", len(seen) == 1 + MAX_RETRIES and e["source"] == "fallback"
              and {k: tuple(v) for k, v in e["bounds"].items()} == seed_bounds() and e["n_rejected"] == 4)
        check("retry feedback names the violation", seen[0] is None and "envelope" in (seen[1] or ""))

        def crashes(summaries, cur, feedback=None):
            raise ValueError("boom")

        run_arm("A4", 2, 16, tmp / "t6", mock=True, provider=crashes)
        e = json.loads((tmp / "t6" / "A4_s2" / "bounds_log.jsonl").read_text().splitlines()[0])
        check("provider exception is contained and falls back", e["source"] == "fallback")

        # 6. cache locking
        ev = Evaluator(tmp / "t7" / "cache", True)
        cfg = to_config({k: _seed(k)[0] for k in KNOBS})
        dead = tmp / "t7" / "cache" / (cfg_hash(cfg) + ".lock")
        dead.mkdir(parents=True)
        (dead / "owner").write_text(f"{socket.gethostname()} 999999999")      # a pid that cannot exist
        t0 = time.time(); res, hit = ev(cfg)
        check("lock left by a dead process is taken over", res["status"] in ("ok", "timing_fail")
              and not hit and time.time() - t0 < 30 and not dead.exists())
        with ThreadPoolExecutor(max_workers=4) as ex:
            dup = list(ex.map(ev, [to_config({k: _seed(k)[1] for k in KNOBS})] * 4))
        check("identical configs in one batch are synthesized once", sum(1 for _, h in dup if not h) == 1
              and len({json.dumps(r, sort_keys=True) for r, _ in dup}) == 1)

        # 7. objective
        check("tool error scores J_FAIL", objective({"status": "tool_error"}) == J_FAIL)
        check("reference scores 1.0", abs(objective({"status": "ok", "area": A0, "d_eff_ps": T0}) - 1.0) < 1e-12)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\nSELFTEST", "PASSED" if ok else "FAILED", f"(optuna {optuna.__version__}, python {sys.version.split()[0]})")
    return ok


def status():
    for root in sorted(PROJ.glob("runs*")):
        for tf in sorted(root.glob("*/trials.jsonl")):
            rows = [json.loads(l) for l in tf.read_text().splitlines() if l.strip()]
            if rows:
                r = rows[-1]
                fails = sum(1 for x in rows if x["status"] == "tool_error")
                print(f"{root.name}/{tf.parent.name:<10} {len(rows):3d} trials  best J {r['best_J']:.4f}  "
                      f"cpu {r['cum_cpu_s'] / 3600:.1f} h  wall {r['cum_wall_s'] / 3600:.1f} h  tool errors {fails}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["selftest", "smoke", "run", "status"])
    ap.add_argument("--arm", choices=list(ARMS))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n", type=int, default=N_DEFAULT)
    ap.add_argument("--mock", action="store_true")
    ap.add_argument("--provider")
    a = ap.parse_args()
    if a.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    elif a.cmd == "smoke":
        run_arm("A2", 0, 8, PROJ / "runs_smoke")
        status()
    elif a.cmd == "status":
        status()
    else:
        if not a.arm:
            ap.error("--arm is required")
        if not a.mock and not FROZEN:
            sys.exit("Refusing a production run: the space and reference are not frozen "
                     "(FROZEN = False). Use --mock or `smoke`.")
        run_arm(a.arm, a.seed, a.n, PROJ / ("runs_mock" if a.mock else "runs"), a.mock, a.provider)
        status()
