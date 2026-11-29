import json, os, math, sys
from statistics import median as med

DBG = os.environ.get('DBG')
lg = math.log
PX, PQ, PD, PB = (float(x) for x in os.environ.get("PP", "5 0.85 3 0.5").split())
PH = [float(x) for x in os.environ.get("PH", "0.5 1 2").split()]
RC = float(os.environ.get("RC", "0.8"))
SG = float(os.environ.get("SG", "4"))
SE, ST = int(os.environ.get("SE", "1")), float(os.environ.get("ST", "0.08"))
RM = float(os.environ.get("RM", "1"))
HM = int(os.environ.get("HM", "0"))
HB = float(os.environ.get("HB", "3"))
HW, HE, HR = (float(x) for x in os.environ.get("HP", "20 15 12").split())


def q(a, p):
    a = sorted(a)
    return a[min(len(a) - 1, int(p * len(a)))]


def dbg(*a):
    if DBG:
        print(*a, file=sys.stderr)


def classify(T, V):
    n = len(T)
    Y = [lg(v) for v in V]
    # --- floor (inactive) readings: a big gap in the sorted log values with a much lower cluster
    L = sorted(Y)
    cut = -1e9
    for g in sorted(range(n - 1), key=lambda k: L[k] - L[k + 1])[:30]:
        if L[g + 1] - L[g] < lg(1.4):
            break
        c = (L[g] + L[g + 1]) / 2
        hi = [k for k in range(n) if Y[k] > c]
        # a low block wholly before the high block may just be a baseline before a step: demand a wider ratio
        need = lg(8) if n - hi[0] - len(hi) < 0.1 * (n - len(hi)) else lg(3)
        # isolated high readings are glitches, not activity: the high side must mostly come in runs
        runs = sum(1 for a, b in zip([-9] + hi, hi) if b - a > 1)
        if len(hi) > 2 and runs < 0.75 * len(hi) and med(L[:g + 1]) < med(L[g + 1:]) - (need if len(hi) > 5 else lg(8)):
            cut = c
            break
    act = [k for k in range(n) if Y[k] > cut]
    ta = [T[k] for k in act]
    # rules A and B
    if len(act) < 15 or ta[-1] - ta[0] < 14:
        return 'insufficient_data', None
    ya = [Y[k] for k in act]
    m = len(act)
    # restart points: first active reading after floor readings or a long silent gap
    rs = {0} | {j for j in range(1, m) if ta[j] - ta[j - 1] > (1.5 if act[j] - act[j - 1] > 1 else SG)}
    sg = 1.4826 * med([abs(ya[j] - ya[j - 1]) for j in range(1, m)]) / math.sqrt(2)
    G = max(lg(1.6), 6 * sg)
    # isolated glitches
    gl = set()
    p = 0  # last non-glitch reading
    for j in range(1, m):
        a = ya[j] - ya[p]
        if j < m - 1:
            b = ya[j] - ya[j + 1]
            if abs(a) > G and abs(b) > G and a * b > 0 and abs(ya[p] - ya[j + 1]) < G:
                gl.add(j)
                continue
        elif m > 2 and abs(a) > G and abs(ya[p] - ya[p - 1]) < G:
            gl.add(j)
            continue
        p = j
    # clean readings with restart flag (within 3 days after a restart) and segment id
    t, y, rw, sgid, st = [], [], [], [], []
    lr, sid = -1e9, 0
    for j in range(m):
        if j in rs:
            lr = ta[j]
            sid += 1
        if j not in gl:
            if t and ta[j] - t[-1] > 3:
                sid += 1
            t.append(ta[j]); y.append(ya[j]); rw.append(j and ta[j] - lr < 3); sgid.append(sid); st.append(j > 0 and j in rs)
    N = len(t)
    # thin very long series to <= ~1500 points (medians of consecutive groups)
    w = -(-N // 1500)
    if w > 1:
        idx = range(0, N, w)
        t = [t[i] for i in idx]  # start time of each group keeps onsets on readings
        y = [med(y[i:i + w]) for i in idx]
        rw = [rw[i] for i in idx]
        sgid = [sgid[i] for i in idx]
        st = [any(st[i:i + w]) for i in idx]
        N = len(t)
    s = [med([y[j] for j in range(max(0, k - 2), min(N, k + 3)) if sgid[j] == sgid[k]]) for k in range(N)]
    dl = max(lg(1.1), PD * sg)
    dbg('sg', round(sg, 3), 'dl', round(dl, 3), 'glitches', [round(ta[j], 1) for j in gl],
        'restarts', sorted(round(ta[j], 1) for j in rs))
    # --- departure scan
    res = None
    k = 0
    while k < N:
        if k < 6 or t[k] - t[0] < 10:
            k += 1
            continue
        # envelope from earlier settled readings (fall back to looser sets when few)
        pre = [j for j in range(k) if not rw[j] and t[j] < t[k] - PX]
        if len(pre) < 6:
            pre = [j for j in range(k) if not rw[j]]
            if len(pre) < 6:
                pre = list(range(k))
        e = q([s[j] for j in pre], PQ)
        thr = e + dl
        if s[k] <= thr:
            k += 1
            continue
        j = k
        while j < N and s[j] > thr:
            j += 1
        if j - k < 3 or (t[j - 1] - t[k] < 1 and j < N):
            k = j
            continue
        i = k
        while i < j - 1 and y[i] <= e + PB * dl:
            i += 1
        while i > 0 and y[i - 1] > e + PB * dl:
            i -= 1
        on = (t[i - 1] + t[i]) / 2 if i else t[0]
        bl = med([y[i2] for i2 in pre])
        lab = shape(t, y, s, on, bl, sg, k, j)
        dbg('departure', round(t[k], 2), 'onset', round(on, 2), 'e', round(e, 3), 'bl', round(bl, 3), lab)
        if lab == 0:
            k = j  # too little before the onset: not a confirmable change here
            continue
        if lab is None:
            break  # not confirmable (too close to the end)
        if lab == 1 or lab == 'spike_recovery' and st[i]:
            k = j  # recurring level or restart transient: keep scanning
            continue
        if lab == 'sustained_rise':
            on = hinge(t, s, on, t[k]) if HM else hinge0(t, y, bl, on, t[k])
        res = (lab, on)
        break
    if res:
        return res
    # --- rule C: an elevated tail of 2..5 clean readings
    pre = [j for j in range(N - 6) if not rw[j]] or list(range(N))
    e = q([s[j] for j in pre], PQ) + dl
    R = max(s[j] for j in pre)  # highest earlier operating level
    yc = [ya[j] for j in range(m) if j not in gl]
    tc = [ta[j] for j in range(m) if j not in gl]
    k = len(yc)
    while k > 0 and yc[k - 1] > e:
        k -= 1
    if 2 <= len(yc) - k <= 5 and k:
        f = tc[k]
        p = max(x for x in ta if x < f)
        r = max(ta[x] for x in rs if ta[x] <= f)
        dbg('C tail', len(yc) - k, 'f', f, 'p', p, 'restart', r, 'tail', round(med(yc[k:]), 3), 'R', round(R, 3))
        if ta[-1] - (p + f) / 2 < 7 and (r == ta[0] or f > r) and med(yc[k:]) > R + RM * dl:
            return 'insufficient_data', None
    return 'no_change', None


def shape(t, y, s, on, bl, sg, kd, jd):
    post = [k for k in range(len(t)) if t[k] >= on]
    prei = [k for k in range(len(t)) if t[k] < on]
    if len(prei) < 6 or t[prei[-1]] - t[prei[0]] < 10:
        return 0
    if len(post) < 7 or t[post[-1]] - t[post[0]] < 14:
        return None
    pt = [t[k] for k in post]
    py = [y[k] for k in post]
    t0, t1 = pt[0], pt[-1]
    D = t1 - t0
    we = t1 - max(2, 0.15 * D)
    E = med([v for x, v in zip(pt, py) if x >= we])
    mid = [v for x, v in zip(pt, py) if t0 + D / 3 <= x < we]
    m2 = med(mid) if mid else E
    m3 = med([v for x, v in zip(pt, py) if x >= t0 + 2 * D / 3])
    P = max(s[k] for k in post)
    dbg('  B', round(bl, 3), 'P', round(P, 3), 'E', round(E, 3), 'm2', round(m2, 3), 'rec', round((E - bl) / (P - bl), 2), 'rise', round((E - m2) / max(1e-9, E - bl), 2))
    if E - bl < 0.5 * (P - bl):
        # a level that comes back after recovering is a recurring operating level, not a spike
        kp = max(range(kd, jd), key=lambda k: s[k])
        P = s[kp]
        kr = next((k for k in range(kp, len(t)) if s[k] < bl + 0.5 * (P - bl)), len(t))
        run = 0
        for k in range(kr, len(t)):
            run = run + 1 if s[k] > bl + RC * (P - bl) else 0
            if run >= 3:
                return 1
        return 'spike_recovery'
    if (E if SE else m3) - m2 > max(ST * ((E if SE else m3) - bl), 2 * sg):
        return 'sustained_rise'
    return 'step_stable'


def hinge0(t, y, b, on, td):
    b = med([y[k] for k in range(len(t)) if on - HE <= t[k] < on - HB] or [b])
    W = [k for k in range(len(t)) if on - HW <= t[k] <= td + max(3, td - on)]
    best, bt = 1e18, on
    for c in W:
        tau = t[c]
        if tau > td:
            break
        if tau < on - HR:
            continue
        sxx = sxy = sse = 0.0
        for k in W:
            r = y[k] - b
            if t[k] < tau:
                sse += r * r
            else:
                d = t[k] - tau
                sxx += d * d; sxy += d * r; sse += r * r
        if sxx:
            sse -= sxy * sxy / sxx
        if sse < best:
            best, bt = sse, tau
    return bt


def hinge(t, y, on, td):
    # refine a gradual onset: least-squares fit of y = b + a * max(0, t - tau) ** p over the whole series
    W = [k for k in range(len(t)) if on - HW <= t[k] <= (td + HE * (td - on) + 3 if HE >= 0 else 1e9)]
    t, y = [t[k] for k in W], [y[k] for k in W]
    w = -(-len(t) // 400)
    t, y = t[::w], y[::w]
    C = [x for x in t if max(t[0] + 3, on - HR) <= x <= td]
    C = C[::-(-len(C) // 150)] or [on]
    best, bt = 1e18, on
    for p in PH:
        for tau in C:
            n = sf = sff = sy = sfy = 0.0
            for x, v in zip(t, y):
                f = max(0.0, x - tau) ** p
                n += 1; sf += f; sff += f * f; sy += v; sfy += f * v
            dd = n * sff - sf * sf
            if dd <= 0:
                continue
            a = (n * sfy - sf * sy) / dd
            b0 = (sy - a * sf) / n
            sse = sum((v - b0 - a * max(0.0, x - tau) ** p) ** 2 for x, v in zip(t, y))
            if a > 0 and sse < best:
                best, bt = sse, tau
    return bt


def main():
    I = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    O = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    for f in os.listdir(I):
        if f.endswith('.in'):
            d = json.loads(open(os.path.join(I, f), encoding='utf-8').read())
            T, V = zip(*sorted(zip(d['timestamps'], d['values'])))
            lab, on = classify(list(T), list(V))
            if on is not None:
                on = min(max(on, T[0]), T[-1])
            open(os.path.join(O, f[:-3] + '.out'), 'w', encoding='utf-8').write(json.dumps({'label': lab, 'onset_time': on}) + '\n')


main()
