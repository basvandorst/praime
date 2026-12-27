"""h232: pooled T^2, weights, cross term and the compensation identity, per cut, with
bootstrap bars over Y; sign-flip surrogate for every cut."""
import sys, json, math
import numpy as np

CUTS = ['C1_frag', 'C2_parity', 'C3_hash', 'C4_phase', 'C5_short']
NB = 400


def stats(SA, QA, SB, QB, nboot=NB, seed=7):
    """pooled T_A^2, T_B^2, w_A, P, and the identity residual."""
    def f(idx):
        qa, qb = QA[idx].sum(), QB[idx].sum(); q = qa + qb
        ta = (SA[idx] ** 2).sum() / qa; tb = (SB[idx] ** 2).sum() / qb
        p = (SA[idx] * SB[idx]).sum() / q
        t = ((SA[idx] + SB[idx]) ** 2).sum() / q
        return ta, tb, qa / q, p, t
    n = SA.size
    base = f(np.arange(n))
    rng = np.random.default_rng(seed)
    bs = np.array([f(rng.integers(0, n, n)) for _ in range(nboot)])
    return base, bs.std(axis=0)


def main():
    for tag in sys.argv[1:]:
        d = json.load(open(tag))
        rows = d['rows']; Yc = d['Yc']
        S = np.array([r['S'] for r in rows]); Q = np.array([r['Q'] for r in rows])
        Sf = np.array([r['Sflip'] for r in rows])
        T2 = (S ** 2).sum() / Q.sum(); T2f = (Sf ** 2).sum() / Q.sum()
        rng = np.random.default_rng(11)
        bsT = np.array([( (S[i]**2).sum()/Q[i].sum() )
                        for i in (rng.integers(0, len(rows), len(rows)) for _ in range(NB))])
        print(f"\n=== Y={Yc:.1e}  nY={len(rows)}  runs/Y={np.mean([r['n'] for r in rows]):.0f} ===")
        print(f"  WHOLE: T^2(all narrow runs) = {T2:.4f} +- {bsT.std():.4f}"
              f"   sign-flip surrogate = {T2f:.4f}   (null 1)")
        print(f"  adjacency: sum B_i B_(i+1) / sum B^2 = "
              f"{np.array([r['adj'] for r in rows]).sum()/Q.sum():+.4f}")
        print(f"  {'cut':10s} {'w_A':>6s} {'T_A^2':>16s} {'T_Ac^2':>16s} {'2P':>16s} "
              f"{'identity resid':>15s} {'flip T_A^2':>10s}")
        for c in CUTS:
            A = np.array([r[c] for r in rows])
            (ta, tb, wa, p, t), (sa, sb, sw, sp, st) = stats(A[:, 0], A[:, 1], A[:, 2], A[:, 3])
            (fa, fb, _, fp, ft), _ = stats(A[:, 4], A[:, 5], A[:, 6], A[:, 7], nboot=1)
            resid = wa * ta + (1 - wa) * tb + 2 * p - t
            print(f"  {c:10s} {wa:6.3f} {ta:9.4f}+-{sa:.4f} {tb:9.4f}+-{sb:.4f} "
                  f"{2*p:+9.4f}+-{2*sp:.4f} {resid:+15.2e} {fa:10.4f}")
            # decomposition of the compensation
            dA = wa * (ta - 1); dB = (1 - wa) * (tb - 1)
            print(f"             deficit w_A(T_A^2-1) = {dA:+.4f}   excess w_Ac(T_Ac^2-1) = {dB:+.4f}"
                  f"   2P = {2*p:+.4f}   sum = {dA+dB+2*p:+.4f}  (= T^2-1 = {t-1:+.4f})"
                  f"   |2P|/|dA| = {abs(2*p)/max(abs(dA),1e-12):.3f}")


main()
