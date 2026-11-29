#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads every .in file in MAKEFUN_INPUT_DIR (default /input) and writes the
matching .out file in MAKEFUN_OUTPUT_DIR (default /output).  Each input is
one JSON line {"timestamps": [...], "values": [...]}; each output is one
JSON line {"label": ..., "onset_time": ...}.

Method (Python standard library only, fully deterministic):

  1. Split inactive floor readings away from active readings.  Floor
     readings sit in a tight low cluster separated from the active level
     by a multiplicative gap, or in a low run whose level is far below
     the readings around it.
  2. Apply the insufficient-data rules on the active readings: fewer
     than 15 of them, or an active span under 14 days, wins outright.
  3. Drop isolated glitches: a reading far from the medians on both
     sides of it.
  4. Find the first sustained upward departure from the early baseline
     on a rolling-median series, refine its onset, then classify the
     post-onset shape as a step, a continuing rise, a spike that
     recovers, or a brief transient (which is no change).
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery", "no_change",
          "insufficient_data")

# --- small robust statistics helpers -------------------------------------


def median(xs):
    """Median of a sequence (0.0 for an empty one)."""
    if not xs:
        return 0.0
    s = sorted(xs)
    n = len(s)
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def quantile_sorted(s, q):
    """Linear-interpolation quantile of an already sorted sequence."""
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def mad_sigma(xs):
    """Robust sigma from the median absolute deviation."""
    if not xs:
        return 0.0
    m = median(xs)
    return 1.4826 * median([abs(x - m) for x in xs])


def rolling_median(xs, width):
    """Centred rolling median; the window shrinks at the edges."""
    n = len(xs)
    if n == 0:
        return []
    half = width // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(xs[lo:hi]))
    return out


def linfit(xs, ys):
    """Least-squares slope and intercept of y against x."""
    n = len(xs)
    if n < 2:
        return 0.0, (ys[0] if ys else 0.0)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0.0:
        return 0.0, my
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    return slope, my - slope * mx


# --- step 1: inactive floor readings --------------------------------------


def floor_gap_threshold(values):
    """Largest multiplicative gap in the low end of the value distribution.

    Looks at values below half the median (falling back to half the 75th
    percentile) and takes the biggest jump of at least 2x whose lower
    side is at most 0.25 in absolute terms.  A genuine low baseline is
    never that close to zero, while the sensor floor always is.
    """
    s = sorted(v for v in values if v > 0.0)
    if len(s) < 4:
        return None
    med = median(s)
    for ref in (med, quantile_sorted(s, 0.75)):
        zone = 0.5 * ref
        best = None
        for i in range(len(s) - 1):
            if s[i] > zone:
                break
            if s[i] <= 0.0:
                continue
            ratio = s[i + 1] / s[i]
            if ratio >= 2.0 and s[i] <= 0.25:
                if best is None or ratio > best[0]:
                    best = (ratio, s[i])
        if best is not None:
            return best[1]
    return None


def floor_run_mask(ts, vs):
    """Mark runs of very low readings that sit far below their neighbours.

    A maximal run of at least 4 consecutive readings at or below 0.2
    whose median is at most 0.15 and under 40% of the median level just
    before or just after the run is an inactive stretch: the sensor was
    off and logged its floor instead of the vibration.
    """
    n = len(vs)
    mask = [False] * n
    i = 0
    while i < n:
        if vs[i] > 0.2:
            i += 1
            continue
        j = i
        while j < n and vs[j] <= 0.2:
            j += 1
        if j - i >= 4:
            run_med = median(vs[i:j])
            before = vs[max(0, i - 5):i]
            after = vs[j:min(n, j + 5)]
            low_enough = run_med <= 0.15
            below_before = bool(before) and run_med < 0.4 * median(before)
            below_after = bool(after) and run_med < 0.4 * median(after)
            if low_enough and (below_before or below_after):
                for k in range(i, j):
                    mask[k] = True
        i = j
    return mask


def split_floor(ts, vs):
    """Return (active_t, active_v) with floor readings removed."""
    thresh = floor_gap_threshold(vs)
    runs = floor_run_mask(ts, vs)
    active_t = []
    active_v = []
    for t, v, in_run in zip(ts, vs, runs):
        if in_run:
            continue
        if thresh is not None and v <= thresh:
            continue
        active_t.append(t)
        active_v.append(v)
    return active_t, active_v


# --- step 3: isolated glitches --------------------------------------------


def remove_glitches(ts, vs):
    """Drop single readings that disagree with the medians on both sides.

    A genuine step agrees with one side, a spike peak agrees with its
    neighbours, but a lone glitch is far from both.  Edge readings are
    judged against their one available side.
    """
    n = len(vs)
    if n < 5:
        return list(ts), list(vs)
    keep_t = []
    keep_v = []
    for i in range(n):
        prev = vs[max(0, i - 3):i]
        nxt = vs[i + 1:min(n, i + 4)]
        prev_med = median(prev) if prev else None
        next_med = median(nxt) if nxt else None
        glitch = False
        if prev_med is not None and next_med is not None:
            hi = max(prev_med, next_med)
            lo = min(prev_med, next_med)
            if vs[i] > 2.5 * hi or vs[i] < 0.4 * lo:
                glitch = True
        elif prev_med is not None:
            if vs[i] > 2.5 * prev_med or vs[i] < 0.4 * prev_med:
                glitch = True
        elif next_med is not None:
            if vs[i] > 2.5 * next_med or vs[i] < 0.4 * next_med:
                glitch = True
        if not glitch:
            keep_t.append(ts[i])
            keep_v.append(vs[i])
    return keep_t, keep_v


# --- step 4: departure, onset, shape --------------------------------------


def baseline_level(logs, times):
    """Early baseline level and drift slope in log space.

    Both come from the first quarter of the series only: a change
    anywhere later must never drag the baseline up.  The slope is the
    regression slope inside that quarter, clipped so the total drift
    over the whole series stays under 0.15 in log space (about 16%).
    """
    n = len(logs)
    if n == 0:
        return 0.0, 0.0, 0.0
    q = max(1, n // 4)
    first = logs[:q]
    level = median(first)
    t_first = median(times[:q])
    if q >= 8:
        slope, _ = linfit(times[:q], first)
    else:
        slope = 0.0
    span = times[-1] - times[0] if n > 1 else 1.0
    cap = 0.15 / max(span, 1.0)
    slope = max(-cap, min(cap, slope))
    return level, slope, t_first


def elevated_run(logs, times, start, level, slope, t_ref, delta):
    """Indices of the elevated run starting at `start` (one dip allowed).

    Returns the list of elevated indices; a run ends after two
    consecutive readings back at or below the baseline.
    """
    run = []
    dips = 0
    for i in range(start, len(logs)):
        expect = level + slope * (times[i] - t_ref)
        if logs[i] > expect + delta:
            run.append(i)
            dips = 0
        else:
            dips += 1
            if dips >= 2:
                break
    return run


def classify(ts, vs):
    """Classify one series; returns (label, onset_time or None)."""
    n = len(ts)
    if n < 4:
        return "insufficient_data", None

    # Step 1: floor readings out.
    at, av = split_floor(ts, vs)

    # Step 2: insufficient-data rules A and B, on active readings.
    if len(at) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    # Step 3: glitches out (shape work only; the counts above already
    # used the full active set, glitches included).
    ct, cv = remove_glitches(at, av)
    if len(ct) < 15:
        return "insufficient_data", None

    logs = [math.log(max(v, 1e-9)) for v in cv]
    level, slope, t_ref = baseline_level(logs, ct)

    # Noise of the smoothed series, from the steadier end of it.
    smooth = rolling_median(logs, 7)
    q = max(3, len(smooth) // 4)
    sig_first = mad_sigma(smooth[:q])
    sig_last = mad_sigma(smooth[-q:])
    sig_s = min(sig_first, sig_last) if (sig_first or sig_last) else 0.05
    sig_s = max(sig_s, 0.02)
    delta = max(0.08, 2.5 * sig_s)

    short = rolling_median(logs, 3)
    sig_s3 = max(mad_sigma(short[:q]), 0.02)
    walk_width = max(2.0 * sig_s3, 0.06)

    # Scan for departures, skipping brief transients, until a real one
    # is found or the series ends.
    start = 0
    while True:
        dep = None
        for i in range(start, len(smooth)):
            expect = level + slope * (ct[i] - t_ref)
            if smooth[i] <= expect + delta:
                continue
            strong = smooth[i] > expect + 2.0 * delta
            run = 0
            for k in range(i, min(len(smooth), i + 4)):
                if smooth[k] > level + slope * (ct[k] - t_ref) + delta:
                    run += 1
                else:
                    break
            if run >= 4 or (strong and run >= 2):
                dep = i
                break
        if dep is None:
            return "no_change", None

        # How long does the elevation last, on the clean readings?
        run = elevated_run(logs, ct, dep, level, slope, t_ref, delta)
        if len(run) < 3 or (run and ct[run[-1]] - ct[run[0]] < 1.0):
            # A brief restart transient: ignore it and look further on.
            start = run[-1] + 1 if run else dep + 1
            if start >= len(smooth):
                return "no_change", None
            continue

        # Refine the onset by walking back on the short median series
        # to the last reading still consistent with the baseline.
        last_base = -1
        for i in range(dep, -1, -1):
            expect = level + slope * (ct[i] - t_ref)
            if short[i] <= expect + walk_width:
                last_base = i
                break
        on_idx = last_base + 1
        if on_idx >= len(ct):
            on_idx = dep
        onset = ct[on_idx]

        # Confirmed-change minima, counted on active readings.
        before = [t for t in at if t < onset]
        after = [t for t in at if t >= onset]
        if len(before) < 6 or (before and (before[-1] - before[0]) < 10.0):
            # No confirmed baseline before this departure: an early
            # noise burst, typically.  Skip it and look further on
            # instead of concluding anything from it.
            start = run[-1] + 1 if run else dep + 1
            if start >= len(smooth):
                return "no_change", None
            continue
        if len(after) < 7 or (after and (after[-1] - after[0]) < 14.0):
            return _tail_or_insufficient(at, av, cv, onset)

        # Shape of the post-onset period.
        post_logs = logs[on_idx:]
        if not post_logs:
            return "no_change", None
        end_n = max(3, min(7, len(post_logs) // 3 if len(post_logs) >= 3 else 1))
        level_end = median(post_logs[-end_n:])
        # Peak and recovery in value space: the log-space ratio
        # understates how far a spike comes back, because the log
        # compresses the top of the range.  The short (3-reading)
        # median peak is steadier than the raw maximum but is not
        # smeared the way the 7-reading median is.
        peak_val = math.exp(max(short[on_idx:])) \
            if on_idx < len(short) else math.exp(level_end)
        base_val = math.exp(level)
        end_val = math.exp(level_end)
        if peak_val > base_val:
            recovery = (peak_val - end_val) / (peak_val - base_val)
        else:
            recovery = 0.0

        # A spike: a multi-day elevation that comes most of the way back.
        if (peak_val >= 1.4 * base_val and recovery >= 0.5
                and len(run) >= 4
                and ct[run[-1]] - ct[run[0]] >= 2.0):
            return "spike_recovery", onset

        # Still rising, or flat at the new level?  Compare the level a
        # few readings after the onset with the level at the end,
        # skipping the first readings to clear the transition itself:
        # a step at the start of the window would otherwise look like
        # a rising trend in a regression over the whole post period.
        if level_end >= level + max(0.05, 0.5 * delta):
            k = max(3, min(7, len(post_logs) // 4))
            if len(post_logs) > 3 + k:
                early_post = median(post_logs[3:3 + k])
            else:
                early_post = median(post_logs[:k])
            late_post = median(post_logs[-k:])
            if late_post - early_post > 0.2:
                # A continuing rise: pin the onset by extrapolating
                # the early climb back to the baseline level.
                fit_lo = max(0, on_idx - 6)
                fit_hi = min(len(ct), on_idx + 10)
                fslope, finter = linfit(ct[fit_lo:fit_hi],
                                        cv[fit_lo:fit_hi])
                base_val = math.exp(level)
                if fslope > 1e-9:
                    cross = (base_val - finter) / fslope
                    if ct[0] <= cross <= ct[on_idx]:
                        onset = cross
                return "sustained_rise", onset
            return "step_stable", onset

        # Elevated for a while, then back near the baseline, without the
        # height or duration of a spike: a transient, not a change.
        if peak_val >= 1.4 * base_val and recovery >= 0.5:
            return "spike_recovery", onset
        return "no_change", None


def _tail_or_insufficient(at, av, cv, onset):
    """A departure too close to the end to confirm.

    A return to a level the series already held is no change; anything
    else this late cannot be confirmed, so it is insufficient data.
    """
    tail = [v for t, v in zip(at, av) if t >= onset]
    if len(tail) >= 2:
        tail_med = median(tail)
        early = cv[:max(6, len(cv) // 6)]
        if early and abs(math.log(max(tail_med, 1e-9))
                         - math.log(max(median(early), 1e-9))) < 0.2:
            return "no_change", None
    return "insufficient_data", None


# --- entry point ------------------------------------------------------------


def solve_case(data):
    """Classify one parsed input dict."""
    try:
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
    except (KeyError, TypeError, ValueError):
        return {"label": "insufficient_data", "onset_time": None}
    if len(ts) != len(vs) or len(ts) == 0:
        return {"label": "insufficient_data", "onset_time": None}
    label, onset = classify(ts, vs)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = ts[0]
        onset = round(float(onset), 4)
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    jobs = []
    if len(argv) >= 3:
        jobs.append((argv[1], argv[2]))
    else:
        try:
            names = sorted(os.listdir(in_dir))
        except OSError:
            names = []
        for name in names:
            if name.endswith(".in"):
                stem = name[:-3]
                jobs.append((os.path.join(in_dir, name),
                             os.path.join(out_dir, stem + ".out")))
    os.makedirs(out_dir, exist_ok=True)
    for in_path, out_path in jobs:
        try:
            with open(in_path, "r", encoding="utf-8") as fh:
                data = json.loads(fh.read().strip())
            answer = solve_case(data)
        except Exception:
            answer = {"label": "insufficient_data", "onset_time": None}
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(answer) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
