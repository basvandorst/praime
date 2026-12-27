"""h232: the compensation identity for an arbitrary cut of the narrow runs.

For a partition A / A^c of the runs:  S_A = sum_{r in A} B_r,  Q_A = sum_{r in A} B_r^2,
pooled T_A^2 = sum_Y S_A^2 / sum_Y Q_A  (= 1 under independent random signs),
w_A = sum_Y Q_A / sum_Y Q,  P = sum_Y S_A S_Ac / sum_Y Q.
Identity (algebra):  w_A T_A^2 + w_Ac T_Ac^2 + 2P = T^2.
"""
import sys, math, json, hashlib
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

CUTS = ['C1_frag', 'C2_parity', 'C3_hash', 'C4_phase', 'C5_short']


def runs_of(Y, xs, x2, minim=core.minim):
    out = minim(Y, xs, x2)
    a, k = out[0], out[1]
    g = Y / xs.astype(np.float64) ** 3
    alpha = (Y % xs) / xs.astype(np.float64)
    t = alpha - a
    psi = (t - np.floor(t)) - 0.5
    nar = k > 0.44 * g ** (-1 / 6)
    if not nar.any():
        return None
    xn = xs[nar]; pn = psi[nar]; kn = k[nar]; x2n = x2[nar]
    rn = Y % x2n
    jn = np.rint(kn * rn / x2n.astype(np.float64)).astype(np.int64) % kn
    nn = Y // x2n
    gap = np.diff(xn) != 1
    sr = np.flatnonzero(np.concatenate(([True], gap)))
    sp = np.flatnonzero(np.concatenate(([True], gap | (np.diff(kn) != 0)
                                        | (np.diff(nn) != 0) | (np.diff(jn) != 0))))
    B = np.add.reduceat(pn, sr)
    ends = np.append(sr[1:], xn.size)
    ell = (ends - sr).astype(np.int64)
    x0 = xn[sr]
    ridx = np.searchsorted(sr, sp, side='right') - 1
    frag = np.bincount(ridx, minlength=sr.size) == 1
    V = float((alpha >= a).sum())
    return B, ell, x0, frag, V


def masks(Y, B, ell, x0, frag):
    m = {}
    m['C1_frag'] = frag
    m['C2_parity'] = (np.arange(B.size) % 2) == 0
    h = np.array([hashlib.sha1(int(v).to_bytes(8, 'little')).digest()[0] & 1
                  for v in x0], dtype=bool)
    m['C3_hash'] = h
    m['C4_phase'] = ((Y % x0) / x0.astype(np.float64)) < 0.5
    m['C5_short'] = ell <= np.median(ell)
    return m


def main():
    Yc, nY, seed = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
    X = int(math.isqrt(Yc) // 2)
    xs, x2 = core.block(X)
    rng = np.random.default_rng(seed)
    rows = []
    for Y in np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY)):
        r = runs_of(int(Y), xs, x2)
        if r is None:
            continue
        B, ell, x0, frag, V = r
        M = masks(int(Y), B, ell, x0, frag)
        sgn = rng.choice([-1.0, 1.0], size=B.size)
        Bf = np.abs(B) * sgn                      # sign-flip surrogate, same magnitudes
        row = {'Y': int(Y), 'n': int(B.size), 'V': V,
               'S': float(B.sum()), 'Q': float((B * B).sum()),
               'Sflip': float(Bf.sum()),
               'nfrag': int(frag.sum()), 'ellfrag': float(ell[frag].mean()),
               'ppos': float((B[frag] > 0).mean()),
               'gl2': float((Yc / x0[frag].astype(float) ** 3 * ell[frag] ** 2).mean()),
               'adj': float((B[:-1] * B[1:]).sum())}
        for c in CUTS:
            a = M[c]
            row[c] = [float(B[a].sum()), float((B[a] * B[a]).sum()),
                      float(B[~a].sum()), float((B[~a] * B[~a]).sum()),
                      float(Bf[a].sum()), float((Bf[a] * Bf[a]).sum()),
                      float(Bf[~a].sum()), float((Bf[~a] * Bf[~a]).sum())]
        rows.append(row)
    json.dump({'Yc': float(Yc), 'X': X, 'seed': seed, 'rows': rows},
              open(f'd{int(math.log10(Yc))}.json', 'w'))
    print(f"Y={Yc:.1e} nY={len(rows)} runs/Y={np.mean([r['n'] for r in rows]):.0f} "
          f"frag/Y={np.mean([r['nfrag'] for r in rows]):.0f} "
          f"ell_frag={np.mean([r['ellfrag'] for r in rows]):.2f} "
          f"p(+)={np.mean([r['ppos'] for r in rows]):.5f} "
          f"<gl2>={np.mean([r['gl2'] for r in rows]):.5f}")


main()
