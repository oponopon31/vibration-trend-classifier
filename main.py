"""Vibration trend classification and onset estimation.

Reads one irregularly sampled vibration series (JSON line with
``timestamps`` and ``values``) from MAKEFUN_INPUT_DIR and writes one JSON
line ``{"label": ..., "onset_time": ...}`` to MAKEFUN_OUTPUT_DIR.

Method (all statistics robust, standard library only, deterministic):
  1. Work in log space. Iteratively detect low "floor" readings logged
     during inactive periods (a large gap below the operating level, with
     floor readings interleaved through, or surrounding, the operating
     readings), and drop them from the active set.
  2. Remove isolated single-reading glitches (a reading far from both
     neighbours while the neighbours agree).
  3. Bin the surviving readings in time and take robust per-bin medians.
  4. Compare four models on the bin levels: flat, step (two means),
     kink (two line segments = sustained rise), spike (three means with
     recovery), using SSE ratios plus robust-sigma gates, and apply the
     brief's rules A/B/C for ``insufficient_data``.
  5. Onset is refined from the bin boundary to the bracketing active
     readings (step/spike), or from the median of hockey-stick fits in
     log and original scale plus the kink join (rise).
"""

import json
import math
import os
import statistics
import sys


def med(xs):
    return statistics.median(xs)


def mad(xs, c=None):
    c = med(xs) if c is None else c
    return med([abs(x - c) for x in xs]) or 1e-9


def find_floor(t, y):
    """Indices of low floor readings logged during inactive periods.

    Iteratively looks for a large gap in the sorted log-values below the
    operating level. Pass 1 requires the gap to sit below the median;
    pass 2 (only when pass 1 finds nothing) is the majority-floor test:
    the low cluster surrounds a minority high cluster in time with no
    low readings inside the high cluster's window, and the gap is huge
    (floor is a small fraction of the operating level). A spike cannot
    pass pass 2: baseline readings keep coming interleaved through the
    spike window. A step cannot pass: its low cluster has no readings
    after the change.
    """
    floor = set()
    remaining = [i for i in range(len(y))]
    for _ in range(3):
        if len(remaining) < 10:
            break
        yr = [y[i] for i in remaining]
        med_y = med(yr)
        order = sorted(range(len(yr)), key=lambda k: yr[k])
        ys = [yr[k] for k in order]
        found = False
        for cutoff, surround in ((med_y, False), (None, True)):
            cands = []
            for k in range(len(ys) - 1):
                g = ys[k + 1] - ys[k]
                if g > 0.4 and (cutoff is None or ys[k] < cutoff):
                    cands.append((ys[k], ys[k + 1], g))
            cands.sort()
            for lo, hi, g in cands:
                thr = (lo + hi) / 2
                L = [remaining[k] for k in range(len(yr)) if yr[k] < thr]
                U = [remaining[k] for k in range(len(yr)) if yr[k] >= thr]
                if len(L) < 2 or len(U) < 7:
                    continue
                tUmin, tUmax = min(t[i] for i in U), max(t[i] for i in U)
                nL_in = sum(1 for i in L if tUmin < t[i] < tUmax)
                nL_after = sum(1 for i in L if t[i] > tUmax)
                nL_before = sum(1 for i in L if t[i] < tUmin)
                spread = max(y[i] for i in L) - min(y[i] for i in L)
                if surround:
                    ok = (g > 1.5 and len(L) > len(U) and nL_before >= 2
                          and nL_after >= 2 and nL_in == 0)
                elif g > 0.7:
                    ok = nL_in >= 2 or (spread > 1.1 and nL_after == 0)
                else:
                    medL = med([y[i] for i in L])
                    medU = med([y[i] for i in U])
                    ok = nL_in >= 3 and (medU - medL) > 1.0
                if ok:
                    floor.update(L)
                    remaining = U
                    found = True
                    break
            if found:
                break
        if not found:
            break
    return floor


def remove_glitches(t, y):
    """Drop isolated single-reading spikes/dips (sensor glitches)."""
    n = len(y)
    keep = [True] * n
    for i in range(n):
        prev = [y[j] for j in range(max(0, i - 3), i)]
        nxt = [y[j] for j in range(i + 1, min(n, i + 4))]
        if prev and nxt:
            pm, nm = med(prev), med(nxt)
            if abs(pm - nm) < 0.4 and abs(y[i] - (pm + nm) / 2) > 0.7:
                keep[i] = False
        elif prev and len(prev) >= 2:
            pm = med(prev)
            if abs(y[i] - pm) > 0.9 and (max(prev) - min(prev)) < 0.4:
                keep[i] = False
        elif nxt and len(nxt) >= 2:
            nm = med(nxt)
            if abs(y[i] - nm) > 0.9 and (max(nxt) - min(nxt)) < 0.4:
                keep[i] = False
    return [i for i in range(n) if keep[i]]


def make_bins(tc, yc, width):
    """Time-binned robust medians: (bin time, bin level, bin count)."""
    buckets = {}
    t0 = tc[0]
    for ti, yi in zip(tc, yc):
        buckets.setdefault(int((ti - t0) // width), []).append((ti, yi))
    B = []
    for b in sorted(buckets):
        pts = buckets[b]
        B.append((med([p[0] for p in pts]), med([p[1] for p in pts]), len(pts)))
    return B


class Fits:
    """Prefix-sum helpers for segment mean / line SSE on bin levels."""

    def __init__(self, T, L):
        self.T, self.L = T, L
        n = len(T)
        self.S1 = [0.0]
        self.S2 = [0.0]
        self.ST = [0.0]
        self.STT = [0.0]
        self.STL = [0.0]
        for k in range(n):
            self.S1.append(self.S1[-1] + L[k])
            self.S2.append(self.S2[-1] + L[k] * L[k])
            self.ST.append(self.ST[-1] + T[k])
            self.STT.append(self.STT[-1] + T[k] * T[k])
            self.STL.append(self.STL[-1] + T[k] * L[k])

    def seg_sse(self, a, b):
        m = b - a
        if m <= 0:
            return 0.0
        s = self.S1[b] - self.S1[a]
        return (self.S2[b] - self.S2[a]) - s * s / m

    def seg_mean(self, a, b):
        return (self.S1[b] - self.S1[a]) / (b - a)

    def line(self, a, b):
        m = b - a
        if m < 2:
            return self.seg_sse(a, b), 0.0, self.seg_mean(a, b)
        st = self.ST[b] - self.ST[a]
        stt = self.STT[b] - self.STT[a]
        sl = self.S1[b] - self.S1[a]
        stl = self.STL[b] - self.STL[a]
        s2 = self.S2[b] - self.S2[a]
        den = m * stt - st * st
        if den <= 1e-12:
            return self.seg_sse(a, b), 0.0, sl / m
        slope = (m * stl - st * sl) / den
        inter = (sl - slope * st) / m
        sse = (s2 - 2 * inter * sl - 2 * slope * stl + m * inter * inter
               + 2 * inter * slope * st + slope * slope * stt)
        return max(sse, 0.0), slope, inter


def hockey_onset(T, L, C, tc, j_hint=None):
    """Continuous hockey-stick fit: flat pre (median), then a line through
    (tau, pre). Returns (cost, tau, slope, pre) for the best tau at a bin
    boundary, or None. Caller passes log- or original-scale levels."""
    nb = len(T)
    cum = [0]
    for c in C:
        cum.append(cum[-1] + c)

    def pre_ok(j):
        return cum[j] >= 6 and (T[j - 1] - tc[0]) >= 10

    def post_ok(j):
        return (cum[nb] - cum[j]) >= 7 and (tc[-1] - T[j]) >= 14

    best = None
    for j in range(1, nb):
        if not pre_ok(j) or not post_ok(j):
            continue
        tau = (T[j - 1] + T[j]) / 2
        pre = med(L[:j])
        num = 0.0
        den = 0.0
        for k in range(j, nb):
            dt = T[k] - tau
            num += dt * (L[k] - pre)
            den += dt * dt
        slope = num / den if den > 0 else 0.0
        if slope <= 0:
            continue
        cost = 0.0
        for k in range(j):
            cost += abs(L[k] - pre) / max(abs(L[k]), 1e-9)
        for k in range(j, nb):
            pred = pre + slope * (T[k] - tau)
            cost += abs(L[k] - pred) / max(abs(L[k]), 1e-9)
        if best is None or cost < best[0]:
            best = (cost, tau, slope, pre)
    return best


def refine_onset(tc, yc, T, j, pre_level, post_level, noise):
    """Refine a bin-boundary onset to the midpoint of the bracketing
    active readings around the transition."""
    tj = T[j]
    thr = pre_level + 0.5 * (post_level - pre_level)
    lo = None
    for i in range(len(tc)):
        if tc[i] < tj and yc[i] <= pre_level + 2 * noise:
            lo = i
        elif tc[i] >= tj:
            break
    hi = None
    start = (lo + 1) if lo is not None else 0
    for i in range(start, len(tc)):
        if yc[i] >= thr:
            hi = i
            break
    if lo is not None and hi is not None:
        return (tc[lo] + tc[hi]) / 2
    if hi is not None:
        return tc[hi]
    return tj


def tail_check(ta, ya, tc, yc, why):
    """Rule C: a clear upward departure only at the very end, with 2-5
    elevated active readings and under 7 days from the midpoint between
    the last pre-departure reading and the first elevated tail reading,
    is insufficient_data. Otherwise no_change."""
    n = len(tc)
    if n < 15:
        # Rule A was already satisfied on the active set (glitches count),
        # so a short post-glitch tail is no_change, not insufficient_data.
        return "no_change", None
    base = med(yc[:int(n * 0.7)])
    noise = max(mad(yc[:int(n * 0.7)], base), 0.02)
    k = n
    while k > 0 and yc[k - 1] > base + max(0.5, 5 * noise):
        k -= 1
    tail = list(range(k, n))
    if 2 <= len(tail) <= 5:
        t_first_tail = tc[k]
        pre_act = [x for x in ta if x < t_first_tail]
        if pre_act:
            mid = (pre_act[-1] + t_first_tail) / 2
            if ta[-1] - mid < 7:
                return "insufficient_data", None
    return "no_change", None


def rise_onset(tc, yc, T, L, C, kink_j):
    """Onset for a rise: median of three estimators (log hockey-stick
    tau, original-scale hockey-stick tau, kink join midpoint)."""
    est = []
    h_log = hockey_onset(T, L, C, tc)
    if h_log is not None:
        est.append(h_log[1])
    vc = [math.exp(y) for y in yc]
    gaps = sorted(tc[i + 1] - tc[i] for i in range(len(tc) - 1))
    mgap = gaps[len(gaps) // 2] if gaps else 1.0
    width = max((tc[-1] - tc[0]) / 200.0, mgap, 0.25)
    Bo = make_bins(tc, vc, width)
    To = [b[0] for b in Bo]
    Lo = [b[1] for b in Bo]
    Co = [b[2] for b in Bo]
    h_orig = hockey_onset(To, Lo, Co, tc)
    if h_orig is not None:
        est.append(h_orig[1])
    if 0 < kink_j < len(T):
        est.append((T[kink_j - 1] + T[kink_j]) / 2)
    if not est:
        return T[len(T) // 2]
    return med(est)


def classify(t, v):
    """Classify one series. Returns (label, onset_time or None)."""
    y = [math.log(x) for x in v]
    n = len(t)
    floor_idx = find_floor(t, y)
    act = [i for i in range(n) if i not in floor_idx]
    ta = [t[i] for i in act]
    ya = [y[i] for i in act]
    # Rule A: fewer than 15 active readings.
    if len(act) < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    clean = remove_glitches(ta, ya)
    tc = [ta[i] for i in clean]
    yc = [ya[i] for i in clean]
    # No re-check of the 15-reading rule here: rule A counts glitches
    # during active periods, so the active count above is the binding one.
    gaps = sorted(tc[i + 1] - tc[i] for i in range(len(tc) - 1))
    mgap = gaps[len(gaps) // 2] if gaps else 1.0
    span = tc[-1] - tc[0]
    width = max(span / 200.0, mgap, 0.25)
    B = make_bins(tc, yc, width)
    nb = len(B)
    T = [b[0] for b in B]
    L = [b[1] for b in B]
    C = [b[2] for b in B]
    res = []
    for i in range(nb):
        w = L[max(0, i - 2):min(nb, i + 3)]
        res.append(abs(L[i] - med(w)))
    noise = max(med(res), 0.02)
    F = Fits(T, L)
    cum = [0]
    for c in C:
        cum.append(cum[-1] + c)

    def pre_ok(j):
        return cum[j] >= 6 and (T[j - 1] - tc[0]) >= 10

    def post_ok(j):
        return (cum[nb] - cum[j]) >= 7 and (tc[-1] - T[j]) >= 14

    SSE0 = F.seg_sse(0, nb)
    SSEline, _, _ = F.line(0, nb)
    best_step = None
    for j in range(1, nb):
        if not pre_ok(j) or not post_ok(j):
            continue
        m1 = F.seg_mean(0, j)
        m2 = F.seg_mean(j, nb)
        if m2 <= m1:
            continue
        sse = F.seg_sse(0, j) + F.seg_sse(j, nb)
        if best_step is None or sse < best_step[0]:
            best_step = (sse, j, m1, m2)
    best_kink = None
    for j in range(1, nb):
        if not pre_ok(j) or not post_ok(j):
            continue
        s1, sl1, _ = F.line(0, j)
        s2, sl2, _ = F.line(j, nb)
        if sl2 <= sl1 or sl2 <= 0:
            continue
        sse = s1 + s2
        if best_kink is None or sse < best_kink[0]:
            best_kink = (sse, j, sl1, sl2)
    best_spike = None
    for j1 in range(1, nb):
        if not pre_ok(j1) or not post_ok(j1):
            continue
        for j2 in range(j1 + 1, nb):
            if (cum[j2] - cum[j1]) < 3 or (T[j2 - 1] - T[j1]) < 2:
                continue
            if (cum[nb] - cum[j2]) < 3:
                continue
            m1 = F.seg_mean(0, j1)
            m2 = F.seg_mean(j1, j2)
            m3 = F.seg_mean(j2, nb)
            if not (m2 > m1 + 0.3 and m3 - m1 < 0.3 and m2 - m3 > 0.25):
                continue
            sse = F.seg_sse(0, j1) + F.seg_sse(j1, j2) + F.seg_sse(j2, nb)
            if best_spike is None or sse < best_spike[0]:
                best_spike = (sse, j1, j2, m1, m2, m3)

    def robust_sigma(resid):
        return max(1.4826 * med([abs(r) for r in resid]), 0.02)

    # --- spike: elevation with recovery, clearly better than flat/step.
    if best_spike is not None:
        resid = ([L[k] - best_spike[3] for k in range(best_spike[1])]
                 + [L[k] - best_spike[4]
                    for k in range(best_spike[1], best_spike[2])]
                 + [L[k] - best_spike[5] for k in range(best_spike[2], nb)])
        sig = robust_sigma(resid)
        if (best_spike[0] < 0.6 * SSE0
                and (best_spike[4] - best_spike[3]) > 3 * sig):
            if best_step is None or best_spike[0] < 0.85 * best_step[0]:
                j1 = best_spike[1]
                onset = refine_onset(tc, yc, T, j1, best_spike[3],
                                     best_spike[4], noise)
                return "spike_recovery", onset
    # --- sustained rise: kink fit, clearly better than flat/step.
    if best_kink is not None:
        j = best_kink[1]
        post_span = tc[-1] - T[j]
        total = best_kink[3] * post_span
        resid = []
        _, _, inter1 = F.line(0, j)
        _, _, inter2 = F.line(j, nb)
        for k in range(j):
            resid.append(L[k] - (inter1 + best_kink[2] * T[k]))
        for k in range(j, nb):
            resid.append(L[k] - (inter2 + best_kink[3] * T[k]))
        sig = robust_sigma(resid)
        slope_gain = best_kink[3] - best_kink[2]
        if (best_kink[0] < 0.6 * SSE0 and total > 0.5
                and slope_gain * post_span > 0.3):
            if best_step is None or best_kink[0] < 0.85 * best_step[0]:
                onset = rise_onset(tc, yc, T, L, C, best_kink[1])
                return "sustained_rise", onset
    # --- step: persistent plateau, clearly better than flat/line.
    if best_step is not None:
        resid = ([L[k] - best_step[2] for k in range(best_step[1])]
                 + [L[k] - best_step[3] for k in range(best_step[1], nb)])
        sig = robust_sigma(resid)
        step_size = best_step[3] - best_step[2]
        if (best_step[0] < 0.6 * SSE0 and best_step[0] < 0.85 * SSEline
                and step_size > max(0.12, 3 * sig)):
            j = best_step[1]
            onset = refine_onset(tc, yc, T, j, best_step[2], best_step[3],
                                 noise)
            return "step_stable", onset
    # No confirmed change: rule C or no_change.
    return tail_check(ta, ya, tc, yc, "no-model")


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    if not names:
        return 1
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
