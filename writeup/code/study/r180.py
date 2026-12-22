"""Round 180 (preregister/round180.txt): is the +0.002 bits of gap information over the discrete leading-order law the
interior conditioning? Joint law of two consecutive gaps at order 1 of round 47's conditioned expansion (independent
rough interior points, classes mod 30030 averaged exactly), truncated at g1 + g2 <= G; the data and the discrete law
on the same truncation; for the primes (step 2, density 1/lambda) and for the mod-10 loop 1 (step 10, density
1/(4 lambda)). usage: R180_L0=1e9 R180_L1=1.1e9 R180_G=240 R180_OUT=r180_1e9.json python3 r180.py"""
import os, json, math, time
import numpy as np
import common as C
import r47, r178

OUT = r47.OUT; PP = r47.PP
L0 = int(float(os.environ.get('R180_L0', 1e9))); L1 = int(float(os.environ.get('R180_L1', 1.1e9)))
G = int(os.environ.get('R180_G', 240))
ORDER = int(os.environ.get('R180_ORDER', 1))                                  # 1 as registered; 2 as the registered follow-up
PATH = os.path.join(OUT, os.environ.get('R180_OUT', 'r180_1e9.json'))
CLS_ALL = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)
SH = r178.SH


def joint_cond1(lam_eff, step, Gmax, loop=False):
    """order-1 conditioned joint law: keys g1 * SH + g2 and weights, g1, g2 multiples of step, g1 + g2 <= Gmax.
    loop = True: only the interior points that are multiples of step compete (round 177's restriction)."""
    rho0 = 1 / (lam_eff * r47.RHO_DEN)
    keys = []; w = []
    for g1 in range(step, Gmax, step):
        for g2 in range(step, Gmax - g1 + 1, step):
            h = g1 + g2
            S3 = float(r47.S_gt(np.array([[0, g1, h]]))[0])
            if S3 == 0:
                continue
            pts = np.array([i for i in range(step if loop else 2, h, step if loop else 2) if i != g1], dtype=np.int64)
            n = len(pts)
            cls = CLS_ALL[(np.gcd(CLS_ALL + g1, PP) == 1) & (np.gcd(CLS_ALL + h, PP) == 1)]
            if n:
                s = r47.S_gt(np.stack([np.zeros(n, np.int64), np.full(n, g1), np.full(n, h), pts], 1)) / S3
                M = (np.gcd(cls[:, None] + pts[None, :], PP) == 1).astype(np.float64)
                p = rho0 * s
                logPi = M @ np.log1p(-p)
                if ORDER >= 2 and n > 1:                                     # Bahadur pair term as in r47.share
                    from itertools import combinations
                    ij = np.array(list(combinations(range(n), 2)), dtype=np.int64)
                    s2 = r47.S_gt(np.stack([np.zeros(len(ij), np.int64), np.full(len(ij), g1), np.full(len(ij), h), pts[ij[:, 0]], pts[ij[:, 1]]], 1)) / S3
                    R = np.zeros((n, n)); rij = s2 / (s[ij[:, 0]] * s[ij[:, 1]]) - 1
                    R[ij[:, 0], ij[:, 1]] = rij; R[ij[:, 1], ij[:, 0]] = rij
                    w_ = p / (1 - p)
                    logPi = logPi + 0.5 * np.sum((M @ ((w_[:, None] * w_[None, :]) * R)) * M, axis=1)
            else:
                logPi = np.zeros(len(cls))
            keys.append(g1 * SH + g2); w.append(rho0 ** 2 * S3 * float(np.sum(np.exp(logPi))) / len(CLS_ALL))
    keys = np.array(keys, np.int64); w = np.array(w); k = w > 0                # patterns with no admissible class have weight 0
    return r178.mi_counts(keys[k], w[k]), float(w.sum())


def discrete(lam_eff, step, Gmax):
    import theory2 as T2
    ev = np.arange(step, Gmax + 1, step)
    A, B = np.meshgrid(ev, ev, indexing='ij'); A = A.ravel(); B = B.ravel(); m = A + B <= Gmax; A, B = A[m], B[m]
    S = T2.S_many(np.stack([np.zeros_like(A), A, A + B], 1)); w = S * np.exp(-(A + B) / lam_eff); k = w > 0
    return r178.mi_counts((A * SH + B)[k], w[k])


def data_truncated(sel, Gmax):
    acc = {}; carry = np.zeros(0, np.int64); tot = 0; kept = 0
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        if sel is not None:
            P = P[P % 10 == sel]
        Q = np.concatenate([carry, P]); g = np.diff(Q)
        k = g[:-1] * SH + g[1:]; ok = (g[:-1] + g[1:]) <= Gmax; tot += len(k); kept += int(ok.sum())
        v, c = np.unique(k[ok], return_counts=True)
        for a, b in zip(v.tolist(), c.tolist()):
            acc[a] = acc.get(a, 0) + b
        carry = Q[-2:]
    I, N, cells = r178.mi_data(acc)
    return I, N, cells, kept / tot


if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001))))
    res = {'lambda': lam, 'L0': L0, 'L1': L1, 'G': G, 'order': ORDER}
    for name, sel, step, lam_eff, Gmax, loop in (('primes', None, 2, lam, G, False), ('loop1_mod10', 1, 10, 4 * lam, 4 * G, True)):
        Id, N, cells, frac = data_truncated(sel, Gmax)
        # the conditioned expansion always uses the primes' rho0 (chance that a rough point is prime); the loop's lower
        # density comes from the restriction of the grid, not from a smaller rho0 (the first run passed 4 lambda here,
        # which gave a joint law of mass 0.8 and an information of 0.39 bits for the loop: a bug, fixed 22 Dec 07:40 UTC)
        (Ic, mass) = joint_cond1(lam, step, Gmax, loop)
        Il = discrete(lam_eff, step, Gmax)
        r = {'I_data': Id, 'pairs': N, 'cells': cells, 'share_kept': frac, 'I_cond1': Ic, 'cond1_mass': mass, 'I_discrete': Il,
             'data_minus_cond1': Id - Ic, 'data_minus_discrete': Id - Il, 'R1_pass': bool(abs(Id - Ic) <= 0.0015), 'R2_pass': bool(Ic > Il)}
        res[name] = r
        print('%s: G = %d (share of pairs kept %.5f), pairs %d; I data %.5f, cond1 %.5f (data - cond1 %+.5f %s), discrete %.5f (data - discrete %+.5f); cond1 > discrete %s; cond1 mass %.4f; %d s' %
              (name, Gmax, frac, N, Id, Ic, Id - Ic, 'ok' if r['R1_pass'] else 'FAIL', Il, Id - Il, 'ok' if r['R2_pass'] else 'FAIL', mass, time.time() - t0), flush=True)
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1)
    print('written', PATH)
