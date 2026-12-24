# Predictions for cell B from the sieved-integer window only (no Legendre symbol of a prime of B is used; P_B is a count).
import numpy as np, itertools
from sympy import primerange
di = np.load("int_B.npz"); ks = di["ks"]; Si = di["Sint"].astype(float); Sismo = di["Ssm"].astype(float); Siro = Si - Sismo
sym = di["sym"]; J = int(di["J"]); K = len(ks)
P = sum(1 for p in primerange(600000, 750000) if p % 4 == 1); delta = P / J
cop = np.all(sym != 0, axis=0)
cross_int = 2 * (Sismo * Siro).mean() / J; cross_int_cop = 2 * (Sismo[cop] * Siro[cop]).mean() / J
own_int = (Sismo ** 2).mean() / J
Esm = delta * Sismo.mean()
# training mean shift of the rough part (cell A): -6.36; scale by sqrt(x) / ln x ratio as a sqrt(P)-type quantity
DA = -6.36; scale = (675000 / 346410) ** 0.5 * (np.log(346410) / np.log(675000)); DB = DA * scale
pred_a = delta * cross_int; pred_b = pred_a + 2 * DB * Esm / P
rows = []
for e in itertools.product([1, -1], repeat=4):
    m = cop.copy()
    for a in range(4): m &= sym[a] == e[a]
    rows.append((e, int(m.sum()), delta * Sismo[m].mean(), delta * Siro[m].mean()))
share = rows[0][1] / cop.sum() * rows[0][2] * rows[0][3] / sum(r[1] / cop.sum() * r[2] * r[3] for r in rows)
print(f"P_B={P} J_B={J} delta={delta:.4f} K={K}; delta*own_sm^int={delta*own_int:.4f}; cross^int={cross_int:.4f} (coprime {cross_int_cop:.4f}); delta*cross^int={pred_a:.4f} (coprime {delta*cross_int_cop:.4f}); E[S_sm] pred={Esm:.2f}")
print(f"Delta_B (scaled from A) = {DB:.2f}; pred (a) pure thinning = {pred_a:.4f}; pred (b) with mean shift = {pred_b:.4f}; all-plus share of the thinned cross term = {share:.3f}")
for r in rows: print(r)
