# gapH151: independent re-implementation of the comb-model profiles f_v(phi), m_v(phi) (plain loops, own reading of the
# docstring in h144/common.py), compared with the h144 tables for a sample of directions.
import math, numpy as np
Y0 = 10 ** 8; NPHI = 50
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M = (d[k] for k in ("Q","Pp","Nn","S","F","M"))
lam = 2 * Nn.astype(float) ** 1.5 / math.sqrt(Y0 + 1)
def prof(lamv, sv, n, nth=128):
    f = np.zeros(NPHI); m = np.zeros(NPHI)
    for b in range(NPHI):
        phi = (b + 0.5) / NPHI; Es = 0.0; Ms = 0.0
        for t in range(nth):
            theta = (t + 0.5) / nth; j = 0
            while True:
                dep = j + phi
                W = math.sqrt(8 * dep / lamv + (dep / n) ** 2)
                c = (theta + j * sv) % 1.0
                # k_j = #{t in Z: |c + t| <= W/2}
                k = math.floor(W / 2 - c) - math.ceil(-W / 2 - c) + 1
                if k >= 1:
                    Es += 1.0 if k >= 2 else 0.0; Ms += k - 1; break
                j += 1
                if j > 200: break
        f[b] = Es / nth; m[b] = Ms / nth
    return f, m
rng = np.random.default_rng(151); idx = np.concatenate([np.where(lam < 0.5)[0][:6], rng.choice(len(Q), 8, replace=False)])
mx = 0.0
for i in idx:
    f, m = prof(float(lam[i]), float(S[i]), int(Nn[i]))
    e = max(np.abs(f - F[i]).max(), np.abs(m - M[i]).max()); mx = max(mx, e)
    print(f"dir (q,p')=({Q[i]},{Pp[i]}) n={Nn[i]} lam={lam[i]:.3f} s={S[i]:.3f}: max|f-F|={np.abs(f-F[i]).max():.2e} max|m-M|={np.abs(m-M[i]).max():.2e}  mean f={f.mean():.4f} mean m={m.mean():.4f}")
print("overall max deviation", mx)
