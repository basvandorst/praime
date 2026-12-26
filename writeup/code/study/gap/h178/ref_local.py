import numpy as np, json, math, sys
from math import gcd

def F_table(M=10000, G=4096):
    # F(c) = -sum_{m!=0} e(mc)/(2 pi i m) * e(sgn(m)/8)/sqrt(2|m|), smoothed tail (Cesaro-type weight)
    c = np.arange(G) / G
    m = np.arange(1, M + 1)
    w = 1.0 - m / (M + 1.0)  # Fejer smoothing
    amp = w / (2 * np.pi * m * np.sqrt(2 * m))
    # term m>0: -e(mc) e(1/8)/(2 pi i m sqrt(2m)); m<0: -e(-mc) e(-1/8)/(2 pi i (-m) sqrt(2m))
    # sum = -(1/(2 pi i)) sum_m (1/(m sqrt(2m))) [e(mc+1/8) - e(-mc-1/8)] = -(1/(2 pi i)) sum 2i sin(2pi(mc+1/8))/(m sqrt(2m))
    # = -(1/pi) sum sin(2 pi (m c + 1/8)) w/(m sqrt(2m))
    F = np.zeros(G)
    for s in range(0, M, 1000):
        mm = m[s:s + 1000]; ww = w[s:s + 1000]
        F -= (np.sin(2 * np.pi * (np.outer(c, mm) + 0.125)) * (ww / (mm * np.sqrt(2 * mm)))).sum(axis=1) / np.pi
    return c, F

def block(Y, X, npts_max=12000):
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    full = len(xs) <= npts_max
    if not full:
        xs = xs[:npts_max]
    xf = xs.astype(np.float64)
    gam = Y / xf ** 3
    beta = (Y % (xs * xs)) / (xs * xs).astype(np.float64)
    Wx = np.floor(1.145 * gam ** (-1 / 3)).astype(np.int64) + 2
    best = np.full(len(xs), np.inf); bk = np.zeros(len(xs), dtype=np.int64)
    for k in range(1, int(Wx.max()) + 1):
        v = k * k * gam + np.abs(k * beta - np.round(k * beta))
        ok = (v < best) & (k <= Wx)
        best[ok] = v[ok]; bk[ok] = k
    a = 1 - best
    u = Y / xf - a
    t = -((u - np.floor(u)) - 0.5)
    return xs, xf, gam, bk, t, full

def crossings(Y, xlo, xhi, k):
    # x* = sqrt(Y/(n + j/k)) in (xlo, xhi], j coprime to k, 0<=j<k (j=0 only for k=1)
    out = []
    vlo = Y / xhi ** 2; vhi = Y / xlo ** 2  # Y/x^2 range
    js = [0] if k == 1 else [j for j in range(1, k) if gcd(j, k) == 1]
    nlo = int(math.floor(vlo)) - 1; nhi = int(math.ceil(vhi)) + 1
    for n in range(nlo, nhi + 1):
        for j in js:
            v = n + j / k
            if v <= 0: continue
            xs_ = math.sqrt(Y / v)
            if xlo < xs_ <= xhi:
                out.append((xs_, n, j))
    return out

def main():
    cF, Ftab = F_table()
    rmsF = float(np.sqrt(np.mean(Ftab ** 2)))
    res = {'rmsF': rmsF, 'maxF': float(np.abs(Ftab).max()), 'blocks': []}
    for Y in (10 ** 9, 3 * 10 ** 8):
        for e in (0.42, 0.46, 0.50):
            X = int(Y ** e)
            xs, xf, gam, bk, t, full = block(Y, X)
            xlo, xhi = xs[0] - 0.5, xs[-1] + 0.5
            Ak = {int(k): float(t[bk == k].sum()) for k in np.unique(bk)}
            sumabs = sum(abs(v) for v in Ak.values())
            C = float(t.sum())
            A1 = Ak.get(1, 0.0)
            # k=1 windows
            cr1 = crossings(Y, xlo, xhi, 1)
            in1 = np.zeros(len(xs), dtype=bool)
            bumps = []; bump_pred_a = []; bump_pred_b = []; gstar_list = []
            for (xst, n, j) in cr1:
                g = Y / xst ** 3; hw = 3 / math.sqrt(g)
                sel = np.abs(xf - xst) <= hw
                in1 |= sel
                b = float(t[sel & (bk == 1)].sum())
                bumps.append(b); gstar_list.append(g)
                ca = (Y / xst + g) % 1.0; cb = (Y / xst) % 1.0
                bump_pred_a.append(-g ** -0.5 * float(np.interp(ca, cF, Ftab)))  # t = -psi, so bump ~ -gamma^-1/2 F(c)
                bump_pred_b.append(-g ** -0.5 * float(np.interp(cb, cF, Ftab)))
            A1_in = float(t[in1 & (bk == 1)].sum())
            bumps = np.array(bumps); gs = np.array(gstar_list)
            norm = bumps * np.sqrt(gs)
            rms_norm = float(np.sqrt(np.mean(norm ** 2))) if len(bumps) else None
            pa = np.array(bump_pred_a); pb = np.array(bump_pred_b)
            def corr(x, y):
                if len(x) < 3: return None
                return float(np.corrcoef(x, y)[0, 1])
            # all Farey windows k <= K0 (block centre)
            gc = Y / (1.5 * X) ** 3; K0 = int(1.145 * gc ** (-1 / 3))
            inall = in1.copy(); ncross = {1: len(cr1)}
            for k in range(2, K0 + 1):
                crk = crossings(Y, xlo, xhi, k)
                ncross[k] = len(crk)
                for (xst, n, j) in crk:
                    g = Y / xst ** 3; hw = 3 / math.sqrt(g)
                    inall |= np.abs(xf - xst) <= hw
            out_all = float(t[~inall].sum())
            P1 = abs(A1_in - A1) <= max(1.0, 0.1 * abs(A1))
            P2 = (rms_norm is not None) and (0.15 <= rms_norm <= 0.35)
            P3 = 0.6 <= abs(A1) / sumabs <= 0.95 if sumabs > 0 else None
            P4 = abs(out_all) <= 0.2 * sumabs
            b = dict(Y=Y, e=e, X=X, npts=len(xs), whole_block=bool(full), K0=K0, gamma_centre=gc,
                     C=C, sum_abs_Ak=sumabs, A1=A1, A1_in_k1_windows=A1_in, A1_outside=A1 - A1_in,
                     frac_k1=abs(A1) / sumabs if sumabs else None,
                     Ak_small={k: Ak.get(k, 0.0) for k in range(1, 7)},
                     n_crossings_by_k={k: v for k, v in ncross.items() if k <= 12}, n_crossings_total=sum(ncross.values()),
                     frac_points_in_all_windows=float(inall.mean()), frac_points_in_k1_windows=float(in1.mean()),
                     sum_t_outside_all_windows=out_all, sum_t_inside_all_windows=float(t[inall].sum()),
                     rms_bump_over_gamma_m12=rms_norm, n_k1=len(bumps),
                     corr_pred_c_plus_gamma=corr(bumps, pa), corr_pred_c=corr(bumps, pb),
                     rms_ratio_bump_to_pred_a=float(np.sqrt(np.mean(bumps ** 2) / np.mean(pa ** 2))) if len(bumps) else None,
                     rms_ratio_bump_to_pred_b=float(np.sqrt(np.mean(bumps ** 2) / np.mean(pb ** 2))) if len(bumps) else None,
                     P1=bool(P1), P2=bool(P2), P3=P3, P4=bool(P4))
            res['blocks'].append(b)
            print(json.dumps(b), flush=True)
    json.dump(res, open('ref_local.json', 'w'), indent=1)
    print('rmsF', rmsF)

main()
