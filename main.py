#!/usr/bin/env python3
"""Vibration trend classification and onset estimation (make.fun program/v1).

Reads each <id>.in JSON line from MAKEFUN_INPUT_DIR (default /input) and
writes {"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13 stdlib only, deterministic.

Method: work in log space (multiplicative noise/cycles). Separate low
inactive (floor) readings by the largest tight low cluster in sorted log
values. Apply insufficient-data rules A/B on active readings. Estimate
baseline/end/peak levels from robust time-window medians, locate the
change point by least-squares piecewise fits, classify by end-vs-peak
geometry and post-onset slope, then refine onset by intersecting the
fitted transition with the baseline level. Rule C (short elevated tail)
is checked when no confirmed change exists.
"""
import json
import math
import os
from itertools import accumulate


def median(xs):
    s = sorted(xs)
    m = len(s)
    if m == 0:
        return 0.0
    mid = m // 2
    if m % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def quantile(sorted_xs, q):
    if not sorted_xs:
        return 0.0
    if len(sorted_xs) == 1:
        return sorted_xs[0]
    pos = q * (len(sorted_xs) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_xs) - 1)
    return sorted_xs[lo] + (sorted_xs[hi] - sorted_xs[lo]) * (pos - lo)


def _two_means_split(sy):
    """Split index in sorted sy from 2-means clustering (prefix sums)."""
    n = len(sy)
    c0, c1 = sy[n // 10], sy[(9 * n) // 10]
    if c1 - c0 < 1e-9:
        return None
    ps = prefix_sums(sy)
    k = n // 2
    for _ in range(30):
        thr = 0.5 * (c0 + c1)
        lo_k, hi_k = 0, n
        while lo_k < hi_k:
            mid = (lo_k + hi_k) // 2
            if sy[mid] <= thr:
                lo_k = mid + 1
            else:
                hi_k = mid
        k = lo_k
        if k == 0 or k == n:
            return None
        n0 = ps[k] / k
        n1 = (ps[n] - ps[k]) / (n - k)
        if abs(n0 - c0) < 1e-12 and abs(n1 - c1) < 1e-12:
            break
        c0, c1 = n0, n1
    return k - 1 if 0 < k < n else None


def detect_floor(t, y):
    """Boolean mask of low inactive readings: a tight low cluster in log
    space separated from the rest by an empty gap (or, failing that, by
    2-means clustering), with guards against mistaking a baseline
    (before a rise/step, or around a spike) for it."""
    n = len(y)
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    gaps = []
    for i in range(n - 1):
        g = sy[i + 1] - sy[i]
        if g >= 0.42:
            gaps.append((g, i))
    gaps.sort(reverse=True)

    def _candidates():
        for item in gaps:
            yield item
        k2 = _two_means_split(sy)
        if k2 is not None:
            yield (0.0, k2)

    span = t[-1] - t[0] if n else 0.0
    for g, i in _candidates():
        low_idx = order[: i + 1]
        high_idx = order[i + 1:]
        if len(high_idx) < 4:
            continue
        if len(low_idx) < (2 if g >= 1.5 else 3):
            continue
        low = sy[: i + 1]
        med_low = median(low)
        mad = median([abs(v - med_low) for v in low])
        if mad > 0.35:
            continue
        med_high = median(sy[i + 1:])
        ratio = math.exp(med_high - med_low)
        t_low = [t[j] for j in low_idx]
        t_high = [t[j] for j in high_idx]
        is_prefix = max(t_low) < min(t_high)
        if is_prefix:
            if ratio < 7.0:
                continue
            hs = sorted(high_idx, key=lambda j: t[j])
            third = max(1, len(hs) // 3)
            trend = median([y[j] for j in hs[-third:]]) - median([y[j] for j in hs[:third]])
            if trend > 0.35:
                continue
        else:
            if ratio < 6.0 and med_low > math.log(0.15):
                continue
            high_confined = span > 0 and min(t_high) > t[0] + 0.15 * span \
                and max(t_high) < t[-1] - 0.15 * span
            low_at_ends = span > 0 and min(t_low) < t[0] + 0.15 * span \
                and max(t_low) > t[-1] - 0.15 * span
            if high_confined and low_at_ends and ratio < 4.0:
                continue
        mask = [False] * n
        for j in low_idx:
            mask[j] = True
        return mask
    return [False] * n


def prefix_sums(xs):
    return list(accumulate(xs, initial=0.0))


def cp_constant(y):
    """Best single change point for piecewise-constant least squares.
    Returns index of first post-change point."""
    m = len(y)
    if m < 4:
        return m // 2
    s1 = prefix_sums(y)
    s2 = prefix_sums([v * v for v in y])
    best_k, best_sse = 1, None
    for k in range(1, m):
        pre = s2[k] - s1[k] * s1[k] / k
        post = (s2[m] - s2[k]) - (s1[m] - s1[k]) ** 2 / (m - k)
        sse = pre + post
        if best_sse is None or sse < best_sse:
            best_sse, best_k = sse, k
    return best_k


def _subsample(xs, cap):
    if len(xs) <= cap:
        return xs
    step = len(xs) / cap
    return [xs[int(i * step)] for i in range(cap)]


def grid_rise_onset(t, v):
    """Onset of a sustained rise by grid search: baseline with slow log
    drift, then a linear / exponential / sqrt rise in raw value; scored
    by mean capped |log residual|. Best-scoring model's hinge wins."""
    m = len(t)
    if m < 10:
        return t[m // 2]
    if m > 500:
        width = (t[-1] - t[0]) / 500.0
        centers, levels, _ = window_levels(t, [math.log(x) for x in v], width)
        t = centers
        v = [math.exp(x) for x in levels]
        m = len(t)
    y = [math.log(x) for x in v]
    cand = list(range(4, m - 3))
    if len(cand) > 200:
        cand = _subsample(cand, 200)
    hint = cp_constant(y)
    cand.sort(key=lambda kk: abs(kk - hint))
    best = None
    best_total = None
    for k in cand:
        tau = t[k]
        dts = [x - tau for x in t]
        sqdts = [math.sqrt(d) if d > 0 else 0.0 for d in dts]
        pre_t = _subsample(t[:k], 40)
        pre_y = _subsample(y[:k], 40)
        slopes = [(pre_y[j] - pre_y[i]) / (pre_t[j] - pre_t[i])
                  for i in range(len(pre_t)) for j in range(i + 1, len(pre_t))
                  if pre_t[j] > pre_t[i]]
        b = median(slopes) if slopes else 0.0
        b = max(-0.01, min(0.01, b))
        log_b = median([y[i] - b * (t[i] - tau) for i in range(k)])
        log_base = [log_b + b * (x - tau) for x in t]
        base = [math.exp(x) for x in log_base]
        for model in ("lin", "exp", "sqrt"):
            ratios = []
            for i in range(k, m):
                dt = dts[i]
                if dt <= 0:
                    continue
                if model == "lin":
                    ratios.append((v[i] - base[i]) / dt)
                elif model == "exp":
                    ratios.append((y[i] - log_base[i]) / dt)
                else:
                    ratios.append((v[i] - base[i]) / sqdts[i])
            s = median(ratios) if ratios else 0.0
            if s <= 0:
                continue
            err = 0.0
            for i in range(m):
                if t[i] < tau:
                    r = abs(y[i] - log_base[i])
                elif model == "exp":
                    r = abs(y[i] - (log_base[i] + s * dts[i]))
                elif model == "lin":
                    r = abs(y[i] - math.log(max(base[i] + s * dts[i], 1e-300)))
                else:
                    r = abs(y[i] - math.log(max(base[i] + s * sqdts[i], 1e-300)))
                err += r if r < 0.5 else 0.5
                if best_total is not None and err >= best_total:
                    break
            else:
                if best is None or err < best_total:
                    best = (err / m, tau)
                    best_total = err
    return best[1] if best else t[m // 2]


def window_levels(t, y, width):
    """Median log-level per time window; returns (centers, levels, counts)."""
    if not t:
        return [], [], []
    t0 = t[0]
    stride = len(t) // 5000 + 1
    buckets = {}
    for i in range(0, len(t), stride):
        buckets.setdefault(int((t[i] - t0) / width), []).append(y[i])
    centers, levels, counts = [], [], []
    for b in sorted(buckets):
        vals = buckets[b]
        centers.append(t0 + (b + 0.5) * width)
        levels.append(median(vals))
        counts.append(len(vals))
    return centers, levels, counts


def edge_level(t, y, from_start):
    """Robust level of the first/last segment: at least 10 readings and
    at least 12 days when available, with high outliers (restart
    transients) trimmed once. Returns (level, count)."""
    m = len(t)
    idx = list(range(m)) if from_start else list(range(m - 1, -1, -1))
    take = []
    for i in idx:
        take.append(i)
        if len(take) >= 10:
            span = abs(t[take[-1]] - t[take[0]])
            if span >= 12.0:
                break
        if len(take) >= max(10, m // 3):
            break
    vals = [y[i] for i in take]
    med = median(vals)
    mad = median([abs(v - med) for v in vals])
    kept = [v for v in vals if v <= med + 2.5 * max(mad, 0.02)]
    if len(kept) >= 4:
        med = median(kept)
    return med, len(take)


def theil_sen_slope(xs, ys):
    slopes = []
    for i in range(len(xs)):
        for j in range(i + 1, len(xs)):
            dx = xs[j] - xs[i]
            if dx > 1e-9:
                slopes.append((ys[j] - ys[i]) / dx)
    return median(slopes) if slopes else 0.0


def classify(t, v):
    n = len(t)
    if n < 15:
        return "insufficient_data", None
    y = [math.log(max(val, 1e-300)) for val in v]
    floor = detect_floor(t, y)

    # Active readings for rules A/B: non-floor, plus isolated floor-valued
    # readings flanked by active readings within 3 days (glitches).
    active_times = []
    for i in range(n):
        if not floor[i]:
            active_times.append(t[i])
        elif 0 < i < n - 1 and not floor[i - 1] and not floor[i + 1] \
                and (t[i] - t[i - 1]) <= 2.0 and (t[i + 1] - t[i]) <= 2.0:
            active_times.append(t[i])
    if len(active_times) < 15:
        return "insufficient_data", None
    if active_times[-1] - active_times[0] < 14.0:
        return "insufficient_data", None

    # Analysis series: active readings minus isolated glitches.
    ta, ya = [], []
    for i in range(n):
        if not floor[i]:
            ta.append(t[i])
            ya.append(y[i])
    m0 = len(ta)
    glitch = [False] * m0
    for i in range(1, m0 - 1):
        neigh = 0.5 * (ya[i - 1] + ya[i + 1])
        if abs(ya[i] - neigh) > 0.85 and abs(ya[i - 1] - ya[i + 1]) < 0.4:
            glitch[i] = True
    t2 = [ta[i] for i in range(m0) if not glitch[i]]
    y2 = [ya[i] for i in range(m0) if not glitch[i]]
    if len(t2) < 10:
        t2, y2 = ta, ya
    m = len(t2)
    # Mild winsorization for least-squares fits.
    sy = sorted(y2)
    lo_c = quantile(sy, 0.02) - 1.0
    hi_c = quantile(sy, 0.98) + 1.0
    yw = [min(max(val, lo_c), hi_c) for val in y2]

    # Noise scale from residuals around a short rolling median (robust
    # to daily/weekly cycles that inflate successive differences).
    resid = []
    rstride = m // 5000 + 1
    for i in range(0, m, rstride):
        lo = max(0, i - 2)
        hi = min(m, i + 3)
        resid.append(abs(y2[i] - median(y2[lo:hi])))
    sigma = 1.4826 * median(resid) if resid else 0.1
    sigma = min(max(sigma, 0.015), 0.5)

    span = t2[-1] - t2[0]
    width = max(7.0, span / 14.0)
    centers, levels, counts = window_levels(t2, y2, width)
    L0, n0 = edge_level(t2, y2, True)
    Lend, nend = edge_level(t2, y2, False)
    peak_levels = [levels[i] for i in range(len(levels)) if counts[i] >= 4]
    _, short_levels, short_counts = window_levels(t2, y2, max(3.0, span / 30.0))
    peak_levels += [short_levels[i] for i in range(len(short_levels)) if short_counts[i] >= 4]
    roll = [median(y2[i:i + 5]) for i in range(max(1, m - 4))] if m >= 5 else []
    if roll:
        peak_levels.append(max(roll))
    if not peak_levels:
        peak_levels = levels
    Lpeak = max(peak_levels) if peak_levels else max(y2)
    shift_end = Lend - L0
    shift_peak = Lpeak - L0
    thr = min(max(0.15, 5.0 * sigma / math.sqrt(max(1, min(n0, nend)))), 0.32)

    def onset_from_split(k, level_hi):
        """Onset time for a step/spike split at index k (first post point):
        walk back to where the smoothed series leaves the baseline band."""
        if k <= 0:
            return t2[0]
        if k >= m:
            return t2[-1]
        delta = level_hi - L0
        band = L0 + 0.3 * delta

        def sm_at(i):
            lo = max(0, i - 1)
            hi = min(m, i + 2)
            return median(y2[lo:hi])

        j = k
        while j > 0 and sm_at(j - 1) > band:
            j -= 1
        if j <= 0:
            return t2[0]
        gap = t2[j] - t2[j - 1]
        if gap > 8.0:
            return t2[j] - 2.0
        return 0.5 * (t2[j - 1] + t2[j])

    label = None
    onset = None
    # Spike candidate: a coherent elevated segment around the peak that
    # rises from the baseline and recovers toward it afterwards.
    is_spike = False
    seg = []
    if m >= 5:
        roll_med = [median(y2[i:i + 5]) for i in range(m - 4)]
        peak_i = max(range(len(roll_med)), key=lambda i: roll_med[i]) + 2
    elif m:
        peak_i = max(range(m), key=lambda i: y2[i])
    else:
        peak_i = 0
    if shift_peak >= thr and m and y2[peak_i] > L0 + 0.5 * shift_peak:
        thr_elev = L0 + 0.5 * shift_peak
        lo_i, gap_run = peak_i, 0
        while lo_i > 0:
            if y2[lo_i - 1] > thr_elev:
                lo_i -= 1
                gap_run = 0
            elif gap_run < 2:
                lo_i -= 1
                gap_run += 1
            else:
                break
        hi_i, gap_run = peak_i, 0
        while hi_i < m - 1:
            if y2[hi_i + 1] > thr_elev:
                hi_i += 1
                gap_run = 0
            elif gap_run < 2:
                hi_i += 1
                gap_run += 1
            else:
                break
        seg = [i for i in range(lo_i, hi_i + 1) if y2[i] > thr_elev]
        if len(seg) >= 3 and (t2[seg[-1]] - t2[seg[0]]) >= 1.5:
            pre_ok = seg[0] >= 6 and (t2[seg[0] - 1] - t2[0] >= 10.0)
            post_ok = (m - seg[0] >= 7) and (t2[-1] - t2[seg[0]] >= 14.0)
            after = list(range(seg[-1] + 1, m))
            after_level = median([y2[i] for i in after[len(after) // 4:]]) if after else None
            rec_ok = after_level is not None and after_level <= L0 + 0.55 * shift_peak \
                and (Lpeak - after_level) >= 0.5 * shift_peak
            # Restart transient: starts at its peak right after an
            # inactive stretch (or near the start) and only decays.
            transient = (seg[0] <= 6 or (t2[seg[0]] - t2[seg[0] - 1]) > 3.0) \
                and y2[seg[0]] >= y2[peak_i] - 0.15 \
                and y2[seg[-1]] <= y2[seg[0]] - 0.08
            # Return to an earlier high regime is not a spike.
            seg_level = median([y2[i] for i in seg])
            earlier_regime = any(
                abs(levels[i] - seg_level) <= 0.15 and counts[i] >= 2
                for i in range(len(centers)) if centers[i] <= t2[0] + 0.3 * span)
            if pre_ok and post_ok and rec_ok and not transient and not earlier_regime:
                is_spike = True
    if is_spike:
        label = "spike_recovery"
        # Onset: intersect the rising edge's trend line with baseline.
        r0 = max(0, seg[0] - 2)
        xs = t2[r0:peak_i + 1]
        ys = y2[r0:peak_i + 1]
        slope = theil_sen_slope(xs, ys) if len(xs) >= 3 else 0.0
        if slope > 1e-9:
            inter = median([ys[i] - slope * xs[i] for i in range(len(xs))])
            onset = (L0 - inter) / slope
            onset = min(max(onset, t2[max(0, seg[0] - 4)]), t2[seg[0]] + 2.0)
        else:
            end_i = seg[-1] + 1
            k2 = cp_constant(yw[:end_i]) if end_i >= 4 else seg[0]
            onset = onset_from_split(k2, Lpeak)
    elif shift_end >= thr:
        k = cp_constant(yw)
        pre_n, post_n = k, m - k
        pre_span = t2[k - 1] - t2[0] if k >= 1 else 0.0
        post_span = t2[-1] - t2[k] if k < m else 0.0
        confirmed = (pre_n >= 6 and pre_span >= 10.0
                     and post_n >= 7 and post_span >= 14.0)
        # Recurring operating levels: both end levels already appear at
        # the opposite end of the series, so the shift is not a change.
        recurring = False
        if len(centers) >= 4:
            early = [levels[i] for i in range(len(centers))
                     if centers[i] <= t2[0] + 0.3 * span and counts[i] >= 2]
            late = [levels[i] for i in range(len(centers))
                    if centers[i] >= t2[-1] - 0.3 * span and counts[i] >= 2]
            tol = min(0.15, 0.4 * shift_end)
            if early and late and min(abs(x - Lend) for x in early) <= tol \
                    and min(abs(x - L0) for x in late) <= tol:
                recurring = True
        if confirmed and not recurring:
            # Rise vs step from post-onset shape.
            post_t = t2[k:]
            post_y = y2[k:]
            pspan = post_t[-1] - post_t[0]
            thirds = []
            for q in range(3):
                seg = [post_y[i] for i in range(len(post_t))
                       if post_t[0] + q * pspan / 3.0 <= post_t[i] < post_t[0] + (q + 1) * pspan / 3.0]
                thirds.append(median(seg) if seg else None)
            pc, pl, pn = window_levels(post_t, post_y, max(7.0, pspan / 8.0))
            slope = theil_sen_slope(pc, pl) if len(pc) >= 3 else 0.0
            late_mid = (thirds[2] - thirds[1]) if thirds[1] is not None and thirds[2] is not None else 0.0
            se = 1.25 * sigma / math.sqrt(max(1, min(pn) if pn else 1))
            if late_mid >= max(0.12, 3.0 * se) or slope * pspan >= 0.25:
                label = "sustained_rise"
                raw = [math.exp(min(max(val, -50.0), 50.0)) for val in yw]
                onset = grid_rise_onset(t2, raw)
            else:
                label = "step_stable"
                onset = onset_from_split(k, Lend)
    if label is None:
        # Rule C: short elevated tail at the very end, nothing confirmed.
        tail_thr = L0 + max(0.18, 3.0 * sigma)
        cnt = 0
        first_tail_t = None
        tail_vals = []
        for i in range(m - 1, -1, -1):
            if y2[i] > tail_thr:
                cnt += 1
                first_tail_t = t2[i]
                tail_vals.append(y2[i])
            else:
                break
        if 2 <= cnt <= 5 and first_tail_t is not None:
            pre_t = None
            for tt in active_times:
                if tt < first_tail_t:
                    pre_t = tt
            if pre_t is not None:
                mid = 0.5 * (pre_t + first_tail_t)
                if active_times[-1] - mid < 7.0:
                    tail_med = median(tail_vals)
                    decaying = tail_vals[0] < tail_vals[-1] - 0.2
                    earlier_regime = any(
                        abs(levels[i] - tail_med) <= 0.15 and counts[i] >= 4
                        for i in range(len(levels) - 1))
                    if not decaying and not earlier_regime:
                        return "insufficient_data", None
        return "no_change", None
    onset = min(max(onset, t[0]), t[-1])
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        label, onset = "insufficient_data", None
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
                data = json.loads(f.read().strip())
            t = [float(x) for x in data["timestamps"]]
            v = [float(x) for x in data["values"]]
            if len(t) == len(v) and len(t) >= 1:
                label, onset = classify(t, v)
        except Exception:
            label, onset = "insufficient_data", None
        out_path = os.path.join(out_dir, stem + ".out")
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
        os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
