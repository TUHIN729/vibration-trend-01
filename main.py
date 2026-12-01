"""Vibration trend classification and onset estimation.

Reads one JSON line per case ({"timestamps": [...], "values": [...]}) from
MAKEFUN_INPUT_DIR (default /input) and writes {"label": ..., "onset_time": ...}
to the matching file in MAKEFUN_OUTPUT_DIR (default /output).

Method (all on log10 amplitudes, which turns multiplicative level changes into
additive shifts and tames heavy-tailed noise):
  * floor/active split -- inactive periods log a low, tight floor cluster.
    A step's two levels must not be mistaken for floor/active, so a clean
    time split only counts as floor when the upper group is a short burst
    (<14 d, the rule-B shape) or the lower group sits at sensor-floor scale.
  * glitch rejection -- isolated readings far from a local median, with
    stable neighbours on both sides, are dropped (glitches still count as
    active timestamps for the confirmation rules).
  * spike detection -- a multi-reading, multi-day run well above the early
    baseline that later recovers toward it.
  * onset -- a sustained jump detector (jump above the recent 90th
    percentile, no return below it for 20 d), with a level-crossing fallback
    anchored on a two-line least-squares scan; each candidate must pass the
    brief's confirmation rules (>=6 pre-onset readings spanning >=10 d,
    >=7 post-onset spanning >=14 d) and a significance test.
  * classification -- spike when the end returns to baseline after a peak;
    sustained rise when the post-onset slope keeps climbing; else a step.
  * rule C -- a clear upward departure only at the very end (2-5 elevated
    readings, under 7 d from the departure midpoint to the last active
    reading) is insufficient data, not a change.
Deterministic, standard library only, O(n log n).
"""

import bisect
import json
import math
import os
import statistics
from pathlib import Path

LOG14 = math.log10(1.4)
LOG135 = math.log10(1.35)
LOG115 = math.log10(1.15)


def _median(xs):
    return statistics.median(xs)


def _medfilt(y, w):
    n = len(y)
    h = w // 2
    return [_median(y[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]


def _split_floor(ts, vs):
    """Return (active_idx, floor_idx). See module docstring for the rule."""
    logs = [math.log10(v) for v in vs]
    n = len(vs)
    med = _median(logs)
    sl = sorted(logs)
    best_gap, best_j = 0.0, -1
    for j in range(n - 1):
        if sl[j + 1] > med:
            break
        g = sl[j + 1] - sl[j]
        if g > best_gap:
            best_gap, best_j = g, j
    if best_gap > 0.15 and best_j >= 1:
        low = sl[:best_j + 1]
        q1 = low[len(low) // 4]
        q3 = low[(3 * len(low)) // 4]
        if q3 - q1 <= 0.30:
            thr = (sl[best_j] + sl[best_j + 1]) / 2
            lo_idx = [i for i in range(n) if logs[i] <= thr]
            hi_idx = [i for i in range(n) if logs[i] > thr]
            lo_t = [ts[i] for i in lo_idx]
            hi_t = [ts[i] for i in hi_idx]
            # Genuine floor readings coexist in time with active readings
            # (interleaved); a step's levels are cleanly split in time.
            interleaved = min(hi_t) < max(lo_t) and max(hi_t) > min(lo_t)
            upper_span = (max(hi_t) - min(hi_t)) if hi_t else 0.0
            low_max = max(vs[i] for i in lo_idx)
            if interleaved or (best_gap > 0.7 and upper_span < 14.0) or low_max <= 0.2:
                return hi_idx, lo_idx
    return list(range(n)), []


def _remove_glitches(ts, vs, act):
    """Drop isolated spikes on active readings; return (clean_idx, glitch_idx)."""
    y = [math.log10(vs[i]) for i in act]
    m = len(act)
    gl = set()
    for k in range(m):
        if k < 3 or k > m - 4:
            continue
        loc = _median(y[k - 3:k] + y[k + 1:k + 4])
        prevm = _median(y[k - 3:k])
        nextm = _median(y[k + 1:k + 4])
        if (abs(y[k] - loc) > 0.4 and abs(prevm - loc) <= 0.25
                and abs(nextm - loc) <= 0.25):
            gl.add(k)
    return ([act[k] for k in range(m) if k not in gl],
            [act[k] for k in gl])


def _lsq(t_, y_):
    n_ = len(t_)
    if n_ == 0:
        return 0.0, 0.0
    if n_ == 1:
        return y_[0], 0.0
    st = sum(t_)
    sy = sum(y_)
    stt = sum(x * x for x in t_)
    sty = sum(x * y for x, y in zip(t_, y_))
    den = n_ * stt - st * st
    b = (n_ * sty - st * sy) / den if abs(den) > 1e-12 else 0.0
    return (sy - b * st) / n_, b


def _two_line_scan(ts, ys):
    """Best two-segment least-squares break on (ts, ys); returns (best, cost1)
    where best is (cost, break_index) or None. Used only as a locator."""
    n = len(ts)
    syy = sum(y * y for y in ys)
    st = sum(ts)
    sy = sum(ys)
    stt = sum(t * t for t in ts)
    sty = sum(t * y for t, y in zip(ts, ys))

    def sse(nn, st_, sy_, stt_, sty_, syy_):
        if nn <= 1:
            return 0.0
        den = nn * stt_ - st_ * st_
        if abs(den) < 1e-12:
            m = sy_ / nn
            return syy_ - nn * m * m
        b = (nn * sty_ - st_ * sy_) / den
        a = (sy_ - b * st_) / nn
        return syy_ - 2 * a * sy_ - 2 * b * sty_ + nn * a * a + 2 * a * b * st_ + b * b * stt_

    cost1 = sse(n, st, sy, stt, sty, syy)
    best = None
    p_n = 0
    p_st = p_sy = p_stt = p_sty = p_syy = 0.0
    for k in range(n):
        t, y = ts[k], ys[k]
        p_n += 1
        p_st += t
        p_sy += y
        p_stt += t * t
        p_sty += t * y
        p_syy += y * y
        nk = k + 1
        if nk < 6 or (n - nk) < 7:
            continue
        if ts[k] - ts[0] < 10.0 or ts[-1] - ts[k + 1] < 14.0:
            continue
        c = (sse(p_n, p_st, p_sy, p_stt, p_sty, p_syy)
             + sse(n - p_n, st - p_st, sy - p_sy, stt - p_stt, sty - p_sty, syy - p_syy))
        if best is None or c < best[0]:
            best = (c, nk)
    if best is None:
        return None, cost1
    return best, cost1


def _rule_c(ct, cy, at):
    """Rule C: an elevated tail of 2-5 readings within 7 days of the end is
    insufficient data; otherwise no change. Returns (label, onset)."""
    n = len(ct)
    b0 = _median(cy)
    thr = b0 + LOG115
    sm3 = _medfilt(cy, 3)
    j = n - 1
    while j >= 0 and sm3[j] > thr:
        j -= 1
    tail = list(range(j + 1, n))
    if 2 <= len(tail) <= 5:
        t_first = ct[tail[0]]
        prev_act = [t for t in at if t < t_first]
        t_last_pre = prev_act[-1] if prev_act else ct[tail[0]]
        gap = at[-1] - (t_last_pre + t_first) / 2
        if gap < 7.0:
            tailmed = _median([cy[k] for k in tail])
            before = sorted(cy[:tail[0]])
            p75 = before[(3 * len(before)) // 4] if before else b0
            decaying = cy[tail[-1]] < cy[tail[0]] - 0.07
            if tailmed - p75 > 0.10 and not decaying:
                return "insufficient_data", None
    return "no_change", None


def _jump_onset(ct, sm3):
    """First sustained jump: a >0.04 dex step in the smoothed series that lands
    above the recent 90th percentile + 0.03 dex and never returns below that
    high-water mark within 20 days. Returns (onset, index) or (None, None)."""
    n = len(ct)
    for i in range(1, n):
        if sm3[i] - sm3[i - 1] <= 0.04:
            continue
        lo = bisect.bisect_left(ct, ct[i] - 25.0)
        if i - lo < 6:
            continue
        if ct[i - 1] - ct[lo] < 10.0:
            continue
        look = sorted(sm3[lo:i])
        h = look[int(0.9 * (len(look) - 1))]
        if sm3[i] <= h + 0.03:
            continue
        nxt = sm3[i:min(n, i + 5)]
        if len(nxt) < 3 or _median(nxt) <= h + 0.03:
            continue
        hi = bisect.bisect_right(ct, ct[i] + 20.0)
        win20 = sm3[i:hi]
        if len(win20) < 2:
            continue
        if min(win20) <= h:
            continue
        return (ct[i - 1] + ct[i]) / 2, i
    return None, None


def _crossing_onset(ct, sm3, tau_prov):
    """First time the smoothed series crosses the pre-change level + 0.07 dex
    and stays above it (time-based persistence). Returns (onset, index,
    pre_level)."""
    n = len(ct)
    lo = bisect.bisect_left(ct, tau_prov - 25.0)
    hi = bisect.bisect_left(ct, tau_prov - 10.0)
    win = sm3[lo:hi]
    if len(win) < 6:
        win = sm3[:bisect.bisect_left(ct, tau_prov - 10.0)]
    if len(win) < 3:
        win = sm3[:max(3, n // 4)]
    pre_level = _median(win)
    thr = pre_level + 0.07
    for i in range(n):
        if sm3[i] <= thr:
            continue
        a = bisect.bisect_left(ct, ct[i] + 2.0)
        b = bisect.bisect_right(ct, ct[i] + 10.0)
        ok = False
        if b - a >= 2 and _median(sm3[a:b]) > thr:
            ok = True
        else:
            b2 = bisect.bisect_right(ct, ct[i] + 14.0)
            if b2 - i >= 3 and _median(sm3[i:b2]) > thr and sm3[b2 - 1] > thr:
                ok = True
        if ok:
            return (ct[i - 1] + ct[i]) / 2 if i > 0 else ct[i], i, pre_level
    return None, None, None


def classify_series(ts, vs):
    """Classify one series. Returns (label, onset_time or None)."""
    act, _flr = _split_floor(ts, vs)
    clean, _gl = _remove_glitches(ts, vs, act)
    # Rules A and B take precedence over any shape.
    if len(act) < 15:
        return "insufficient_data", None
    if ts[act[-1]] - ts[act[0]] < 14.0:
        return "insufficient_data", None
    ct = [ts[i] for i in clean]
    cy = [math.log10(vs[i]) for i in clean]
    at = [ts[i] for i in act]
    n = len(ct)
    if n == 0:
        return "no_change", None
    sm3 = _medfilt(cy, 3)

    # ---- spike detection: a run well above the early baseline that recovers.
    b0g = _median(cy[:max(6, n // 2)])
    thr_e = b0g + LOG14
    runs = []
    i = 0
    while i < n:
        if sm3[i] > thr_e:
            j = i
            while j + 1 < n and sm3[j + 1] > thr_e:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    for (i, j) in runs:
        cnt = j - i + 1
        span = ct[j] - ct[i]
        if cnt < 3 or span < 2.0:
            continue
        before = cy[max(0, i - 10):i]
        if len(before) < 3:
            continue
        loc = _median(before)
        runmed = _median(cy[i:j + 1])
        after = cy[j + 1:]
        if runmed > loc + LOG14 and len(after) >= 5:
            late = _median(after)
            if late < loc + LOG135:
                pre = ct[:i]
                post = ct[i:]
                if (len(pre) >= 6 and pre[-1] - pre[0] >= 10.0
                        and len(post) >= 7 and post[-1] - post[0] >= 14.0):
                    return "spike_recovery", (ct[i - 1] + ct[i]) / 2 if i > 0 else ct[i]

    # ---- two-line scan (locator only) + onset candidates.
    ys5 = _medfilt(cy, 5)
    best, _cost1 = _two_line_scan(ct, ys5)
    tau_prov = ct[best[1]] if best else ct[n // 2]
    cands = []
    jo, joi = _jump_onset(ct, sm3)
    if jo is not None:
        cands.append((jo, joi))
    co, coi, cpre = _crossing_onset(ct, sm3, tau_prov)
    if co is not None and (not cands or abs(co - cands[0][0]) > 1.0):
        # Walk back from the crossing to where the series first left the
        # pre-level band (+0.03 dex), bounded to 14 days, so slow rises get
        # an onset near the true departure instead of the crossing point.
        j = coi
        while j > 0 and sm3[j - 1] > cpre + 0.03 and ct[coi] - ct[j - 1] <= 14.0:
            j -= 1
        if j != coi and j > 0:
            co = (ct[j - 1] + ct[j]) / 2
            coi = j
        cands.append((co, coi))

    for onset, oi in cands:
        # Confirmation rules on active readings (glitches included).
        pre_a = [t for t in at if t < onset]
        post_a = [t for t in at if t >= onset]
        if not (len(pre_a) >= 6 and pre_a[-1] - pre_a[0] >= 10.0
                and len(post_a) >= 7 and post_a[-1] - post_a[0] >= 14.0):
            continue
        # Significance at the candidate onset.
        prew = [cy[k] for k in range(n) if onset - 25.0 <= ct[k] < onset - 5.0]
        if len(prew) < 3:
            prew = [cy[k] for k in range(n) if ct[k] < onset - 5.0] or cy[:6]
        postw = [cy[k] for k in range(n) if onset <= ct[k] < onset + 10.0]
        if len(postw) < 3:
            postw = cy[oi:oi + 7]
        pre_med = _median(prew)
        post_med = _median(postw)
        level_jump = post_med - pre_med
        post_idx = [k for k in range(n) if ct[k] >= onset + 3.0]
        if len(post_idx) >= 3:
            _a, b3 = _lsq([ct[k] for k in post_idx], [ys5[k] for k in post_idx])
        else:
            b3 = 0.0
        post_rise = max(0.0, b3) * (ct[-1] - onset)
        if max(level_jump, post_rise) <= 0.06:
            continue
        # Classify the confirmed change.
        o = _median(cy[oi:oi + 7])
        e = _median(cy[-7:])
        p = max(sm3[oi:])
        if e - pre_med < 0.08 and p - pre_med > 0.15:
            return "spike_recovery", onset
        if post_rise > 0.10 or (e - o) > 0.30:
            return "sustained_rise", onset
        return "step_stable", onset

    return _rule_c(ct, cy, at)


def main():
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    out_dir.mkdir(parents=True, exist_ok=True)
    for in_path in sorted(in_dir.glob("*.in")):
        label, onset = "no_change", None
        try:
            data = json.loads(in_path.read_text(encoding="utf-8"))
            ts = [float(t) for t in data["timestamps"]]
            vs = [float(v) for v in data["values"]]
            if len(ts) >= 4 and len(ts) == len(vs):
                label, onset = classify_series(ts, vs)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label,
               "onset_time": (round(onset, 4) if onset is not None else None)}
        (out_dir / (in_path.stem + ".out")).write_text(
            json.dumps(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
