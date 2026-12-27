import sys, json, math
import numpy as np
for fn in sys.argv[1:]:
    d = json.load(open(fn)); rows = d['rows']
    N = np.array([r['nfrag'] for r in rows], float)
    S = np.array([r['Stot'] for r in rows])
    A = np.array([r['sumB'] for r in rows])
    sg = np.array([r['sgn_sum'] for r in rows])
    Ntot = N.sum()
    # sign bias
    p = 0.5 * (1 + sg.sum() / Ntot)
    sep = math.sqrt(0.25 / Ntot)
    # per-Y consistency of the sign of sg
    frac_pos = float((sg > 0).mean())
    # Stot: pooled mean and its error (per-Y sums are the unit)
    mS = S.mean(); seS = S.std(ddof=1) / math.sqrt(S.size)
    # mean B per fragment
    mB = S.sum() / Ntot
    # per-fragment variance proxy from sum|B|: use rms via cells not stored; use per-Y S variance
    print(f"{fn}: nY={len(rows)} Ntot={Ntot:.0f}")
    print(f"  sign fraction p(+)={p:.5f} +- {sep:.5f}   z={(p-0.5)/sep:+.2f}   frac of Y with sg>0 = {frac_pos:.3f}")
    print(f"  mean B per fragment = {mB:+.5f}")
    print(f"  per-Y Stot: mean={mS:+.4f} +- {seS:.4f}  t={mS/seS:+.2f}   rms={S.std():.3f}")
    print(f"  pooled Stot={S.sum():+.2f}  sum|B|={A.sum():.1f}  ratio={abs(S.sum())/A.sum():.5f}")
    print(f"  mean sum|B|/V = {np.mean(A/np.array([r['V'] for r in rows])):.5f}")
    # cells: signed per phase bin, pooled
    NBv = d['NB']; cn = np.zeros(NBv); cs = np.zeros(NBv); ca = np.zeros(NBv)
    for r in rows:
        for b, v in r['cells'].items():
            i = int(b); cn[i] += v[0]; cs[i] += v[1]; ca[i] += v[2]
    print("  phase-bin counts:", " ".join(f"{int(x)}" for x in cn))
    print("  phase-bin signed:", " ".join(f"{x:+.1f}" for x in cs))
