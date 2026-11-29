#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one case: a UTF-8 JSON line {"timestamps": [...], "values": [...]}
from a .in file in MAKEFUN_INPUT_DIR (default /input) and writes one JSON
line {"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13 standard library only.

Method (all in log10 amplitude space, where level changes are additive):
  1. Floor readings (low values logged while inactive) are separated from
     active readings by the largest gap in the sorted values.
  2. Isolated sensor glitches and brief restart transients (short runs
     right after a gap or an inactive block) have their values excluded,
     but their timestamps still count as active readings.
  3. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  4. A step is found by scanning for the split whose two medians differ
     most significantly, then refined by least-absolute-deviation.
  5. A spike is a multi-reading, multi-day elevation whose tail returns
     to the earlier baseline (and rises above the pre-existing cycle peak).
  6. A sustained rise is found from the kink of a flat-then-quadratic fit;
     the post-kink segment must keep rising (middle third below last third).
  7. Rule C: an upward departure only at the very end, with 2-5 elevated
     readings and under 7 days from its midpoint to the last active
     reading, means insufficient_data.
  8. A change is only labelled when it is confirmed: at least 6 active
     readings strictly before onset spanning at least 10 days, and at
     least 7 at or after onset spanning at least 14 days.

Deterministic: no randomness, no wall-clock use, no I/O besides the
single input and output files.
"""

import json
import math
import os
import statistics
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# ---------------------------------------------------------------- utilities

def median(xs):
    return statistics.median(xs)


def _prefix_sums(ys):
    """Prefix sums of y and y^2 for O(1) segment means / SSE."""
    n = len(ys)
    s = [0.0] * (n + 1)
    q = [0.0] * (n + 1)
    for i, v in enumerate(ys):
        s[i + 1] = s[i] + v
        q[i + 1] = q[i] + v * v
    return s, q


def _seg_mean(s, a, b):
    if b <= a:
        return 0.0
    return (s[b] - s[a]) / (b - a)


def _seg_sse(s, q, a, b):
    if b <= a:
        return 0.0
    m = b - a
    tot = s[b] - s[a]
    return (q[b] - q[a]) - tot * tot / m


def theil_sen(ts, ys):
    n = len(ts)
    if n < 2:
        return 0.0
    slopes = []
    for a in range(n):
        ta = ts[a]
        ya = ys[a]
        for b in range(a + 1, n):
            if ts[b] > ta:
                slopes.append((ys[b] - ya) / (ts[b] - ta))
    return median(slopes) if slopes else 0.0


# ------------------------------------------------------- floor / cleaning

def floor_mask(values):
    """True for readings that belong to the low inactive floor cluster.

    The floor is a tight cluster at the bottom of the value range,
    separated from the active readings by the largest multiplicative gap.
    """
    n = len(values)
    if n < 2:
        return [False] * n
    sv = sorted(values)
    gaps = [math.log10(sv[j + 1] / sv[j]) for j in range(n - 1)]
    j = max(range(len(gaps)), key=lambda k: gaps[k])
    if gaps[j] < 0.15:
        return [False] * n
    lo = sv[: j + 1]
    hi = sv[j + 1 :]
    # A floor-dominated series is only plausible when the floor is
    # absolutely low; otherwise a wide low cluster may be a genuine
    # low operating level.
    if len(lo) > 0.85 * n and lo[-1] > 0.15:
        return [False] * n
    if median(hi) / median(lo) < 2.8:
        return [False] * n
    if lo[-1] > 0.15 and median(hi) / median(lo) < 4.0:
        return [False] * n
    cut = sv[j]
    return [x <= cut for x in values]


def clean_series(ts, values):
    """Split into active readings and a cleaned value series.

    Returns (ta, ya, ct, cy): active times/values (log10, glitch values
    included) and the cleaned times/values with glitch values and
    restart-transient values removed. Active timestamps keep glitches,
    because rules A/B count them.
    """
    ys = [math.log10(x) for x in values]
    fl = floor_mask(values)
    act = [i for i in range(len(ts)) if not fl[i]]
    ta = [ts[i] for i in act]
    ya = [ys[i] for i in act]
    m = len(ta)
    if m == 0:
        return ta, ya, [], []
    # Restart points: the first active reading after a gap of 4+ days,
    # and the end of every floor block.
    restart_pts = []
    for i in range(1, m):
        if ta[i] - ta[i - 1] >= 4.0:
            restart_pts.append(ta[i])
    for i in range(len(ts)):
        if fl[i]:
            restart_pts.append(ts[i])
    restart_pts.sort()
    # Glitch values: a reading far from the median of its +-3 neighbours
    # and far from both immediate neighbours in the same direction.
    gm = [False] * m
    for i in range(m):
        nb = [ya[k] for k in range(max(0, i - 3), min(m, i + 4)) if k != i]
        if len(nb) >= 3 and abs(ya[i] - median(nb)) > 0.35:
            if i == 0 or i == m - 1:
                gm[i] = True
            else:
                d1 = ya[i] - ya[i - 1]
                d2 = ya[i] - ya[i + 1]
                if (d1 > 0.3 and d2 > 0.3) or (d1 < -0.3 and d2 < -0.3):
                    gm[i] = True
    # Restart transients: short runs (<=4 readings, span < 3 days) that
    # deviate from the local median, starting within 3 days after a
    # restart point or within the first 5 days, and returning to baseline.
    ex = [False] * m
    i = 0
    while i < m:
        if gm[i]:
            i += 1
            continue
        lo = max(0, i - 8)
        hi = min(m, i + 9)
        nb = [ya[k] for k in range(lo, hi) if not gm[k]]
        if len(nb) < 4:
            i += 1
            continue
        base = median(nb)
        if abs(ya[i] - base) <= 0.12:
            i += 1
            continue
        sgn = 1 if ya[i] > base else -1
        j = i
        while j < m and not gm[j] and sgn * (ya[j] - base) > 0.12 and (j - i) < 6:
            j += 1
        run = j - i
        span = ta[j - 1] - ta[i] if run > 0 else 0.0
        near_restart = ta[i] <= 5.0 or any(
            0.0 <= ta[i] - rp <= 3.0 for rp in restart_pts
        )
        after = [ya[k] for k in range(j, min(m, j + 3)) if not gm[k]]
        if sgn > 0:
            ret = len(after) == 0 or median(after) - base < 0.12
        else:
            ret = len(after) == 0 or base - median(after) < 0.12
        if run <= 4 and span < 3.0 and near_restart and ret:
            for k in range(i, j):
                ex[k] = True
            i = j
        else:
            i += 1
    keep = [i for i in range(m) if not gm[i] and not ex[i]]
    ct = [ta[i] for i in keep]
    cy = [ya[i] for i in keep]
    return ta, ya, ct, cy


def bin_series(ts, ys, max_bins=250):
    """Bin (time, log value) into at most max_bins time bins.

    Each bin holds the median time and median value of its readings.
    Returns the series unchanged when it already fits.
    """
    m = len(ts)
    if m <= max_bins:
        return list(ts), list(ys)
    span = ts[-1] - ts[0]
    if span <= 0:
        return list(ts), list(ys)
    width = max(1.0, span / max_bins)
    bt = []
    by = []
    i = 0
    while i < m:
        j = i
        edge = ts[i] + width
        while j < m and ts[j] < edge:
            j += 1
        if j == i:
            j = i + 1
        bt.append(median(ts[i:j]))
        by.append(median(ys[i:j]))
        i = j
    return bt, by


# ------------------------------------------------------------- changepoints

def quad_kink(ts, ys):
    """Best kink of a flat-then-quadratic fit, or None.

    Scans candidate kinks (subsampled for speed on long series) and
    fits, for each, a flat pre-segment (median) and a quadratic
    post-segment through the kink level. Returns the midpoint between
    the readings bracketing the best kink.
    """
    m = len(ts)
    if m < 12:
        return None
    cands = list(range(5, m - 5))
    if len(cands) > 80:
        step = len(cands) / 80.0
        cands = sorted({cands[int(k * step)] for k in range(80)})
    best = None
    best_cost = None
    for kk in cands:
        pm = median(ys[:kk])
        cost = sum((v - pm) ** 2 for v in ys[:kk])
        tk = ts[kk]
        pt = [x - tk for x in ts[kk:]]
        py = ys[kk:]
        n2 = len(pt)
        if n2 < 4:
            continue
        suu = sum(x * x for x in pt)
        suuu = sum(x ** 3 for x in pt)
        suuuu = sum(x ** 4 for x in pt)
        suy = sum(pt[j] * (py[j] - pm) for j in range(n2))
        suuy = sum(pt[j] * pt[j] * (py[j] - pm) for j in range(n2))
        det = suu * suuuu - suuu * suuu
        if abs(det) < 1e-9:
            continue
        a = (suy * suuuu - suuy * suuu) / det
        b = (suu * suuy - suuu * suy) / det
        if a < 0.0:
            a = 0.0
        cost += sum(
            (py[j] - pm - a * pt[j] - b * pt[j] * pt[j]) ** 2 for j in range(n2)
        )
        if best_cost is None or cost < best_cost:
            best_cost = cost
            best = kk
    if best is None:
        return None
    return (ts[best - 1] + ts[best]) / 2.0


def _confirm(ta, onset):
    pre = [x for x in ta if x < onset]
    post = [x for x in ta if x >= onset]
    npre = len(pre)
    npost = len(post)
    pspan = (pre[-1] - pre[0]) if npre > 1 else 0.0
    ospan = (post[-1] - post[0]) if npost > 1 else 0.0
    return npre, pspan, npost, ospan


def _rule_c(ta, ct, onset):
    """True when the departure is only at the very end (rule C)."""
    tail = [i for i in range(len(ct)) if ct[i] >= onset]
    if not 2 <= len(tail) <= 5:
        return False
    pre_act = [x for x in ta if x < onset]
    tail_act = [x for x in ta if x >= onset]
    if not pre_act or not tail_act:
        return False
    mid = (pre_act[-1] + tail_act[0]) / 2.0
    return (ta[-1] - mid) < 7.0


def _step_onset(ts, ys, k, lpre, lpost):
    """Onset of a step: midpoint between the last pre-level reading and
    the first post-level reading, with a ramp back-extrapolation when
    the transition spans more than 3 days."""
    d = lpost - lpre
    if d <= 0:
        return (ts[k - 1] + ts[k]) / 2.0
    pre_i = [i for i in range(k) if ys[i] <= lpre + 0.25 * d]
    post_i = [i for i in range(k, len(ts)) if ys[i] >= lpost - 0.25 * d]
    if not pre_i or not post_i:
        return (ts[k - 1] + ts[k]) / 2.0
    t0 = ts[pre_i[-1]]
    t1 = ts[post_i[0]]
    lo = lpre + 0.15 * d
    hi = lpost - 0.15 * d
    trans = [i for i in range(len(ts)) if lo < ys[i] < hi and t0 <= ts[i] <= t1]
    if len(trans) >= 3 and ts[trans[-1]] - ts[trans[0]] > 3.0:
        tt = [ts[i] for i in trans]
        yy = [ys[i] for i in trans]
        mt = sum(tt) / len(tt)
        my = sum(yy) / len(yy)
        den = sum((x - mt) ** 2 for x in tt)
        if den > 0:
            sl = sum((tt[j] - mt) * (yy[j] - my) for j in range(len(tt))) / den
            if sl > 0:
                tc = mt + (lpre - my) / sl
                if t0 - 1.0 <= tc <= t1:
                    return tc
    return (t0 + t1) / 2.0


# ---------------------------------------------------------------- classifier

def classify(ts, values):
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    ta, ya, ct, cy = clean_series(ts, values)
    # Rules A and B use the full active timestamps (glitches count).
    if len(ta) < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None
    m = len(ct)
    if m < 10:
        return "insufficient_data", None
    # Binned copy for the scans (identical when the series is short).
    bt, by = bin_series(ct, cy)
    nb = len(bt)
    diffs = [abs(cy[i + 1] - cy[i]) for i in range(m - 1)]
    sig = max(0.008, median(diffs) / 0.954 if diffs else 0.02)
    ssum, sq = _prefix_sums(by)

    # --- Step scan (upward only): the split maximising the z-score of
    # the difference of the two segment means, then an LAD refinement
    # of the split with the levels held fixed.
    step = None
    best_z = None
    best_k = None
    for k in range(5, nb - 1):
        lpre = _seg_mean(ssum, 0, k)
        lpost = _seg_mean(ssum, k, nb)
        d = lpost - lpre
        if d <= 0:
            continue
        se = 1.2533 * sig * math.sqrt(1.0 / k + 1.0 / (nb - k))
        if se <= 0:
            continue
        z = d / se
        minsize = 0.055 if (nb - k) >= 7 else 0.12
        if d >= minsize and z >= 4.0:
            if best_z is None or z > best_z:
                best_z = z
                best_k = k
    if best_k is not None:
        k = best_k
        lpre = median(by[:k])
        lpost = median(by[k:])
        d = lpost - lpre
        if d > 0:
            # LAD refinement with prefix sums of |y - level|.
            pa = [0.0] * (nb + 1)
            pb = [0.0] * (nb + 1)
            for i, v in enumerate(by):
                pa[i + 1] = pa[i] + abs(v - lpre)
                pb[i + 1] = pb[i] + abs(v - lpost)
            tot_b = pb[nb]
            rk = None
            rc = None
            for kk in range(5, nb - 1):
                c = pa[kk] + (tot_b - pb[kk])
                if rc is None or c < rc:
                    rc = c
                    rk = kk
            if rk is not None:
                lpre2 = median(by[:rk])
                lpost2 = median(by[rk:])
                if lpost2 > lpre2 and (lpost2 - lpre2) >= 0.8 * d:
                    k, lpre, lpost, d = rk, lpre2, lpost2, lpost2 - lpre2
            step = (best_z, k, d, lpre, lpost)

    # --- Spike scan: a bump [a, b) elevated above the pre-segment,
    # with the tail returning to the baseline and the bump rising above
    # the pre-existing cycle peak. Means (prefix sums) shortlist the
    # candidates; medians decide.
    best_sp = None
    cands = []
    for a in range(5, nb - 7):
        for b in range(a + 3, nb - 2):
            if bt[b - 1] - bt[a] < 2.0:
                continue
            bump = _seg_mean(ssum, a, b)
            pre = _seg_mean(ssum, 0, a)
            tail = _seg_mean(ssum, b, nb)
            h = bump - pre
            if h < 0.10:
                continue
            if abs(tail - pre) > max(0.06, 0.45 * h):
                continue
            se = 1.2533 * sig * math.sqrt(1.0 / a + 1.0 / (b - a))
            if se <= 0:
                continue
            z = h / se
            if z >= 4.0:
                cands.append((z, a, b))
    cands.sort(reverse=True)
    for z, a, b in cands[:8]:
        bump = median(by[a:b])
        pre = median(by[:a])
        tail = median(by[b:])
        h = bump - pre
        if h < 0.12:
            continue
        if abs(tail - pre) > max(0.06, 0.45 * h):
            continue
        # Cycle peak of the pre-segment (5-day bin medians).
        pbins = {}
        for i in range(a):
            pbins.setdefault(int(bt[i] // 5), []).append(by[i])
        pbm = [median(vv) for vv in pbins.values()]
        peak = max(pbm) if pbm else pre
        if bump - peak < 0.10:
            continue
        se = 1.2533 * sig * math.sqrt(1.0 / a + 1.0 / (b - a))
        if se <= 0 or h / se < 4.0:
            continue
        if best_sp is None or z > best_sp[0]:
            best_sp = (z, a, b, pre, bump, tail)

    # --- Rise check, anchored on the flat-then-quadratic kink.
    rise = None
    qk = quad_kink(bt, by)
    if qk is not None:
        post_i = [i for i in range(nb) if bt[i] >= qk]
        pre_i = [i for i in range(nb) if bt[i] < qk]
        if len(post_i) >= 7 and len(pre_i) >= 5:
            pt = [bt[i] for i in post_i]
            py = [by[i] for i in post_i]
            if pt[-1] - pt[0] >= 14.0:
                lpre = median([by[i] for i in pre_i])
                pbins = {}
                for i in pre_i:
                    pbins.setdefault(int(bt[i] // 5), []).append(by[i])
                pbmed = [median(vv) for vv in pbins.values()]
                wander = statistics.pstdev(pbmed) if len(pbmed) > 2 else sig
                wander = max(wander, sig)
                sl = theil_sen(pt, py)
                q = len(pt) // 3
                if len(pt) >= 9:
                    midm = median(py[q : 2 * q])
                else:
                    midm = median(py[: len(py) // 2])
                lastm = median(py[-max(3, q) :])
                totrise = lastm - midm
                sd_t = statistics.pstdev(pt) if len(pt) > 1 else 1.0
                se_sl = sig / (math.sqrt(len(pt)) * max(sd_t, 1.0))
                if (
                    sl > 0
                    and totrise >= max(0.08, 2.5 * wander)
                    and se_sl > 0
                    and sl / se_sl >= 2.5
                ):
                    rise = (sl, totrise, qk, lpre)

    # --- Decision: spike, then rise, then step, then no change.
    if best_sp is not None:
        z, a, b, pre, bump, tail = best_sp
        thr = pre + 0.5 * (bump - pre)
        onset = None
        for i in range(a, b):
            if by[i] >= thr:
                onset = (bt[i - 1] + bt[i]) / 2.0 if i > 0 else bt[i]
                break
        if onset is None:
            onset = bt[a]
        # Refine on the raw cleaned readings near the bump start.
        near = [i for i in range(m) if abs(ct[i] - onset) <= 10.0]
        if near:
            lo_i = near[0]
            hi_i = near[-1]
            for i in range(lo_i, hi_i + 1):
                if cy[i] >= thr:
                    onset = (ct[i - 1] + ct[i]) / 2.0 if i > 0 else ct[i]
                    break
        npre, pspan, npost, ospan = _confirm(ta, onset)
        if npre >= 6 and pspan >= 10 and npost >= 7 and ospan >= 14:
            return "spike_recovery", onset

    if rise is not None:
        sl, totrise, qk, lpre = rise
        onset = qk
        # Clamp: the last reading still at baseline before the first
        # clearly-elevated reading bounds the kink from both sides.
        base_lim = lpre + 0.06
        elev_lim = lpre + 0.18
        last_base = None
        first_elev = None
        for i in range(nb):
            if bt[i] <= qk + 30.0 and by[i] <= base_lim:
                last_base = bt[i]
        for i in range(nb):
            if by[i] >= elev_lim:
                first_elev = bt[i]
                break
        if last_base is not None and onset < last_base and (last_base - onset) <= 12.0:
            onset = last_base
        if first_elev is not None and onset > first_elev:
            onset = first_elev
        npre, pspan, npost, ospan = _confirm(ta, onset)
        if npre >= 6 and pspan >= 10 and npost >= 7 and ospan >= 14:
            return "sustained_rise", onset

    if step is not None:
        z, k, d, lpre, lpost = step
        onset = _step_onset(bt, by, k, lpre, lpost)
        # Refine the step onset on raw cleaned readings near the split.
        near = [i for i in range(m) if abs(ct[i] - onset) <= 12.0]
        if len(near) >= 4:
            sub_t = [ct[i] for i in near]
            sub_y = [cy[i] for i in near]
            # Split the window at the binned onset and re-derive levels.
            cut = onset
            pre_w = [y for t, y in zip(sub_t, sub_y) if t < cut]
            post_w = [y for t, y in zip(sub_t, sub_y) if t >= cut]
            if len(pre_w) >= 2 and len(post_w) >= 2:
                lp = median(pre_w)
                lq = median(post_w)
                if lq > lp:
                    refined = _step_onset(sub_t, sub_y, len(pre_w), lp, lq)
                    if abs(refined - onset) <= 12.0:
                        onset = refined
        if _rule_c(ta, ct, onset):
            return "insufficient_data", None
        npre, pspan, npost, ospan = _confirm(ta, onset)
        if npre >= 6 and pspan >= 10 and npost >= 7 and ospan >= 14:
            return "step_stable", onset
        if npost < 7 or ospan < 14:
            return "insufficient_data", None
        return "no_change", None

    return "no_change", None


# -------------------------------------------------------------------- main

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(
            name for name in os.listdir(in_dir) if name.endswith(".in")
        )
    except OSError:
        names = []
    if not names:
        return 1
    in_path = os.path.join(in_dir, names[0])
    stem = names[0][:-3]
    try:
        with open(in_path, "r", encoding="utf-8") as fh:
            case = json.load(fh)
    except (OSError, ValueError):
        return 1
    timestamps = case.get("timestamps") or []
    values = case.get("values") or []
    n = min(len(timestamps), len(values))
    timestamps = [float(x) for x in timestamps[:n]]
    values = [float(x) for x in values[:n]]
    label, onset = classify(timestamps, values)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            onset = timestamps[len(timestamps) // 2] if timestamps else 0.0
        onset = min(max(onset, timestamps[0]), timestamps[-1])
    else:
        onset = None
    out = {"label": label, "onset_time": onset}
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
