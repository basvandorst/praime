# gapH150: which directions carry a non-zero mean residual (model bias) at 1e8; support of q_v.
import json, math, numpy as np
from common import *
Y0 = 10**8; CP = 0.692543094
d = np.load("/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_%d.npz" % Y0); Qd, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
idx = {(int(q), int(p)): i for i, (q, p) in enumerate(zip(Qd, Pp))}; D = len(Qd)
rng = np.random.default_rng(1501); Ys = np.sort(Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), 1500))
Wv = np.zeros((len(Ys), D)); Rv = np.zeros((len(Ys), D)); Kv = np.zeros((len(Ys), D))
for it, Y in enumerate(Ys):
    Y = int(Y); hull, edges = hull_edges(Y)
    for (q, p, k, xm) in edges:
        i = idx.get((q, p))
        if i is not None:
            lam = 2 * (q * p) ** 1.5 / math.sqrt(Y + 1); Wv[it, i] = 1 - CP * (lam / 2) ** (1 / 3) * (k - 1); Kv[it, i] = k - 1
    phi, lam = phases(Y, Nn); Rv[it] = interp_rows(F, phi) - kap * interp_rows(M, phi)
qv = Wv - Rv; mq = qv.mean(0); sq = qv.std(0, ddof=1)
lam0 = 2 * Nn.astype(float) ** 1.5 / math.sqrt(Y0 + 1); xv = np.sqrt(Y0 * Qd / Pp)
o = np.argsort(-np.abs(mq))[:12]
print("direction (q,p') n lambda x_v/A  mean q  sd q  mean E  mean K  f_bar  m_bar")
for i in o:
    print((int(Qd[i]), int(Pp[i])), int(Nn[i]), round(lam0[i], 4), round(xv[i] / math.sqrt(Y0), 4), round(mq[i], 3), round(sq[i], 3), round((Wv[:, i] != 0).mean(), 3), round(Kv[:, i].mean(), 2), round(F[i].mean(), 3), round(M[i].mean(), 2))
print("sum of squared means (bias energy) =", round(float((mq ** 2).sum()), 3), "; without top 3:", round(float((mq ** 2).sum() - (mq[o[:3]] ** 2).sum()), 3))
print("max K over all edges:", int(Kv.max()), "; max kappa*K:", round(float((kap[None, :] * Kv).max()), 3), "; support of q: min", round(float(qv.min()), 3), "max", round(float(qv.max()), 3))
# Var Q without the biased boundary directions
Qm = qv.sum(1); Qm2 = np.delete(qv, o[:3], axis=1).sum(1)
print("sd Q_model", round(float(Qm.std(ddof=1)), 3), "without top-3 bias directions", round(float(Qm2.std(ddof=1)), 3))
json.dump(dict(top=[(int(Qd[i]), int(Pp[i]), float(mq[i]), float(sq[i])) for i in o]), open("outlier_1e8.json", "w"))
