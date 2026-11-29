"""Vibration trend classification and onset estimation.

Angle: end-anchored regime-shape classification in log space. Inactive
floor readings are separated from live readings by 2-means on the log
values below the overall median; isolated glitches are dropped; then the
series is judged by comparing its end level with its start level, with a
middle-hump test for spikes and a tail-only test for insufficient data.
Onset is the midpoint of the two readings bracketing the change, which is
where the reference onsets sit in the public examples.
Stdlib only. Run: MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
"""
import json, math, os, statistics

def med(a):
    return statistics.median(a)

def floor_threshold(v):
    """Return a value threshold separating inactive floor readings, or None."""
    lv = [math.log(x) for x in v]
    m_all = med(lv)
    low = sorted(x for x in lv if x < m_all)
    if len(low) < 6:
        return None
    c0, c1 = low[len(low) // 10], low[9 * len(low) // 10]
    for _ in range(30):
        a = [x for x in low if abs(x - c0) <= abs(x - c1)]
        b = [x for x in low if abs(x - c0) > abs(x - c1)]
        if not a or not b:
            return None
        n0, n1 = sum(a) / len(a), sum(b) / len(b)
        if abs(n0 - c0) < 1e-9 and abs(n1 - c1) < 1e-9:
            c0, c1 = n0, n1
            break
        c0, c1 = n0, n1
    a = [x for x in low if abs(x - c0) <= abs(x - c1)]
    if c1 - c0 > 0.8 and 3 <= len(a) < 0.8 * len(v):
        return math.exp((c0 + c1) / 2)
    return None

def classify(t, v):
    n = len(t)
    thr = floor_threshold(v)
    act = [(tt, vv) for tt, vv in zip(t, v) if thr is None or vv > thr]
    at = [a[0] for a in act]
    # Rule A: fewer than 15 active readings (glitches count as active).
    if len(act) < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days (glitches keep their timestamps).
    if at[-1] - at[0] < 14:
        return "insufficient_data", None
    # Drop isolated glitches: a lone reading far from both neighbours.
    y = [math.log(x[1]) for x in act]
    keep = []
    for i in range(len(y)):
        nb = [y[j] for j in range(max(0, i - 2), min(len(y), i + 3)) if j != i]
        keep.append(abs(y[i] - med(nb)) <= 0.8)
    ct = [at[i] for i in range(len(at)) if keep[i]]
    cy = [y[i] for i in range(len(y)) if keep[i]]
    m = len(ct)
    k = max(7, m // 4)
    b0 = med(cy[:k])
    e = med(cy[-k:])
    # Rule C: a clear upward departure only in the last 2-5 readings, and
    # the last reading is under 7 days past the departure midpoint.
    base = med(cy[:-5]) if m > 10 else b0
    for tail in range(2, 6):
        if m - tail < 6:
            continue
        if med(cy[-tail:]) - base > 0.25 and \
                sum(1 for x in cy[:-tail] if x > b0 + 0.25) < 0.2 * (m - tail):
            mid = (ct[m - tail - 1] + ct[m - tail]) / 2
            if ct[-1] - mid < 7:
                # A return to an earlier high regime does not trigger C.
                if abs(med(cy[-tail:]) - med(cy[:max(6, m // 2)])) > 0.15:
                    return "insufficient_data", None
    # Spike: a middle hump that falls back toward the baseline. The peak is
    # compared with the end level measured over the same window size, so a
    # steep rise (whose last window is its peak) is not mistaken for a spike.
    w = min(max(4, m // 8), 30)
    step = max(1, m // 1500)
    wins = [(i, med(cy[i:i + w])) for i in range(0, m - w + 1, step)]
    pi, p = max(wins, key=lambda q: q[1])
    # Compare the peak with the level AFTER it (the recovery segment); a
    # rise's post-peak level is even higher, a spike's falls back.
    post = cy[pi + w:]
    e_post = med(post) if len(post) >= 7 else med(cy[-w:])
    if p - b0 > 0.30 and p - e_post > 0.30:
        half_p = b0 + 0.5 * (p - b0)
        run = [i for i, wm in wins if wm > half_p]
        if run:
            span = ct[min(m - 1, run[-1] + w - 1)] - ct[run[0]]
            if span >= 5.0 and len(run) >= 2:
                for i in range(1, m - 6):
                    if med(cy[i:i + 3]) > half_p and med(cy[i + 3:i + 7]) > half_p:
                        return "spike_recovery", (ct[i - 1] + ct[i]) / 2
                return "spike_recovery", (ct[pi - 1] + ct[pi]) / 2 if pi > 0 else ct[pi]
    if e - b0 < 0.12:
        return "no_change", None
    # A change persists to the end: find its onset (first sustained crossing
    # of the halfway level, confirmed by the rest of the series staying up).
    half = b0 + 0.5 * (e - b0)
    oi = None
    for i in range(1, m - 3):
        if med(cy[i:i + 7]) > half and med(cy[i:]) > half:
            oi = i
            break
    if oi is None:
        oi = m - 7
    # Refine the onset with the best two-constant split near it (prefix sums).
    pre = [0.0]
    pre2 = [0.0]
    for val in cy:
        pre.append(pre[-1] + val)
        pre2.append(pre2[-1] + val * val)

    def sse(a, b):
        c = b - a
        if c <= 0:
            return 0.0
        s1 = pre[b] - pre[a]
        return pre2[b] - pre2[a] - s1 * s1 / c

    bk, bs = oi, 1e18
    for kk in range(max(6, oi - 12), min(m - 6, oi + 13)):
        s = sse(0, kk) + sse(kk, m)
        if s < bs:
            bs, bk = s, kk
    onset = (ct[bk - 1] + ct[bk]) / 2
    # Rise or step: log-linear slope of the post-onset segment.
    pt, py = ct[bk:], cy[bk:]
    pm = len(pt)
    mt, my = sum(pt) / pm, sum(py) / pm
    den = sum((a - mt) ** 2 for a in pt)
    slope = sum((a - mt) * (b - my) for a, b in zip(pt, py)) / den if den else 0.0
    if slope * (pt[-1] - pt[0]) > 0.30:
        # Rise onset: first single reading clearly above baseline, confirmed
        # by most of the next 7 readings staying above it AND by the series
        # reaching clearly higher within 10 days (a pre-onset drift or a
        # flat stretch just above baseline does not confirm).
        thr_r = b0 + min(0.15, 0.35 * (e - b0))
        need = b0 + min(0.45, 0.6 * (e - b0))
        first = None
        for i in range(1, m - 6):
            if cy[i] > thr_r and sum(1 for x in cy[i + 1:i + 8] if x > thr_r) >= 5:
                if first is None:
                    first = (ct[i - 1] + ct[i]) / 2
                j = i
                while j < m and ct[j] - ct[i] <= 10:
                    j += 1
                if j > i and max(cy[i:j]) > need:
                    return "sustained_rise", (ct[i - 1] + ct[i]) / 2
        if first is not None:
            return "sustained_rise", first
        return "sustained_rise", onset
    return "step_stable", onset

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), encoding="utf-8") as f:
                d = json.load(f)
            label, onset = classify(d["timestamps"], d["values"])
        except Exception:
            label, onset = "insufficient_data", None
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

if __name__ == "__main__":
    main()
