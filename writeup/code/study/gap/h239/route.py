#!/usr/bin/env python3
"""h239, idea 13: price the alternatives to the hull walk on the top third of the band.

Variant A: direct evaluation of floor(Y/x) on every column.
Variant B: fixed Farey windows of length w = floor(1.1447 x Y^(-1/3)), linear model at the window
foot, with the corrections (columns where the true floor differs from the model) counted exactly.
"""
import sys, math, json, time, random
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h125')
import numpy as np
from accel_walk import next_vertex, Counter

C = 0.6925430942
K0C = 1.1447


def B_of(Y):
    B = int(round(Y ** (4 / 9)))
    while (B + 1) ** 9 <= Y ** 4: B += 1
    while B ** 9 > Y ** 4: B -= 1
    return B


def walk_range(Y, xs, xe):
    x0 = xs + 1; y0 = Y // x0 + 1
    cnt = Counter(); n = 0
    while x0 < xe:
        x1, y1, q, p, k = next_vertex(Y, xe, x0, y0, cnt, False, None)
        n += 1; x0, y0 = x1, y1
    return n, cnt


def windows(Y, B, A):
    """exact count of the fixed windows, and the correction statistics."""
    y13 = Y ** (1 / 3)
    x0 = B + 1
    nwin = 0; tot = 0; mx = 0; wsum = 0
    percell = []
    while x0 <= A:
        w = max(1, int(K0C * x0 / y13))
        w = min(w, A - x0 + 1)
        t = np.arange(w, dtype=np.int64)
        xs = x0 + t
        true = Y // xs
        model = (Y * (x0 - t)) // (x0 * x0)
        c = int(np.count_nonzero(true != model))
        nwin += 1; tot += c; wsum += w
        if c > mx: mx = c
        percell.append(c)
        x0 += w
    return nwin, tot, mx, wsum, percell


def run(Y, with_band=True):
    A = math.isqrt(Y); B = B_of(Y)
    t0 = time.time()
    V_top, cnt = walk_range(Y, B, A)
    V_band = None
    if with_band:
        V_band, _ = walk_range(Y, int(Y ** (1 / 3)), A)
    nwin, tot, mx, wsum, percell = windows(Y, B, A)
    L = math.log(A / B)
    mu = C * Y ** (1 / 3) * L
    nwin_pred = (1.0 / K0C) * Y ** (1 / 3) * L
    assert wsum == A - B, (wsum, A - B)
    hist = {}
    for c in percell: hist[c] = hist.get(c, 0) + 1
    return dict(Y=Y, A=A, B=B, cols=A - B, V_top=V_top, V_band=V_band,
                ratio_mu=V_top / mu, frac_band=(V_top / V_band if V_band else None),
                nwin=nwin, nwin_pred=nwin_pred, nwin_ratio=nwin / nwin_pred,
                nwin_over_V=nwin / V_top, corr=tot, corr_per_win=tot / nwin,
                corr_over_V=tot / V_top, corr_max=mx,
                hist={str(k): v for k, v in sorted(hist.items())},
                cols_over_V=(A - B) / V_top, secs=round(time.time() - t0, 1))


if __name__ == '__main__':
    out = {}
    which = sys.argv[1] if len(sys.argv) > 1 else 'main'
    if which == 'main':
        for Y in (10 ** 8, 10 ** 10, 10 ** 12):
            r = run(Y); out[str(Y)] = r
            print('Y=%.0e cols=%d V_top=%d ratio_mu=%.4f frac=%.4f nwin=%d nwinratio=%.4f '
                  'nwin/V=%.3f corr=%d c/win=%.3f c/V=%.3f cmax=%d %.1fs'
                  % (r['Y'], r['cols'], r['V_top'], r['ratio_mu'], r['frac_band'], r['nwin'],
                     r['nwin_ratio'], r['nwin_over_V'], r['corr'], r['corr_per_win'],
                     r['corr_over_V'], r['corr_max'], r['secs']), flush=True)
    elif which == 'fluct':
        random.seed(239)
        rows = []
        for _ in range(30):
            Y = random.randint(10 ** 8, 10 ** 9)
            A = math.isqrt(Y); B = B_of(Y)
            V, _ = walk_range(Y, B, A)
            nwin, tot, mx, wsum, _ = windows(Y, B, A)
            L = math.log(A / B); y13 = Y ** (1 / 3)
            rows.append((Y, V, nwin, tot, V / (C * y13 * L), nwin / ((1 / K0C) * y13 * L)))
            print(rows[-1], flush=True)
        import statistics as st
        for name, i in (('V_top', 4), ('N_win', 5)):
            v = [r[i] for r in rows]
            print('%s normalised: mean %.5f rel sd %.5f min %.4f max %.4f'
                  % (name, st.mean(v), st.pstdev(v) / st.mean(v), min(v), max(v)))
        vt = [r[1] for r in rows]; nw = [r[2] for r in rows]; cr = [r[3] for r in rows]
        out['rows'] = rows
        out['relsd_raw'] = {'V_top': st.pstdev(vt) / st.mean(vt), 'N_win': st.pstdev(nw) / st.mean(nw),
                            'corr': st.pstdev(cr) / st.mean(cr)}
        print('raw rel sd', out['relsd_raw'])
    elif which == 'heldout':
        r = run(4 * 10 ** 12, with_band=False); out['4e12'] = r
        print('HELD OUT', r, flush=True)
    json.dump(out, open('route_%s.json' % which, 'w'), indent=1, default=str)
