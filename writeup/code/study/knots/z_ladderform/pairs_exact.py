# Exact k-averaged HL pair sum for one family: sum_{m != m'} p_m p_m' prod_{q<=Q} f_q(m,m'), with the squarefree-k weights
# (P(k=0 mod q) = 1/(q+1), each nonzero class q/(q^2-1)).  f_q = P_k(q !| n, q !| n')/(1-1/q)^2 for q !| c; (q/(q+1))(q/(q-1))^2 for q | c.
# Compared with the k-conditioned model sum_{m,m'} p p' prod_q B_q(m,m') where B_q assumes the pair residues (m,m') uniform mod q.
import numpy as np, math, sys
from sympy import primerange
XC = 350000; Q = 3000; QS = [q for q in primerange(3, Q)]
WIN = [("a0.1", 0.1), ("a0.3", 0.3), ("a1.0", 1.0), ("L", None)]
F = np.load("famp_A.npz"); C = F["C"]; Hm = F["Hm"]; win = list(F["win"]); CORES = [c for c in range(1, 211) if 210 % c == 0]
def pair_sum(c, s, a, kgrid):
    tot_ex = 0.0; tot_mod = 0.0; tot_p = 0.0; tot_p2 = 0.0
    for k in kgrid:
        if a is None: x1, x2 = 0, 4 * k
        else: x1, x2 = math.ceil(k * (1 - a / 2)), math.ceil(k * (1 + a / 2))
        ms = np.arange(2, int(math.sqrt(4 * k / c)) + 3, 2)
        y = k + s * c * ms ** 2; ok = (y >= x1) & (y < x2) & (y > 4); ms = ms[ok]; y = y[ok]
        p = 2.0 / np.log(y); M = len(ms)
        if M < 2: continue
        # per-prime factors
        fex = np.ones((M, M)); fmod = np.ones((M, M)); fsingle = np.ones(M)
        mm = ms[:, None]; mp = ms[None, :]
        for q in QS:
            if c % q == 0:
                fq = (q / (q + 1.0)) * (q / (q - 1.0)) ** 2; fex *= fq; fmod *= fq; fsingle *= (q / (q + 1.0)) * (q / (q - 1.0)); continue
            m0 = (ms % q == 0)
            Pn = np.where(m0, 1.0 / (q + 1), q / (q * q - 1.0))          # P_k(q | n_m)
            same = ((mm - mp) % q == 0) | ((mm + mp) % q == 0)            # m'^2 = m^2 mod q  -> q | h
            Pboth = np.where(same, Pn[:, None], 0.0)
            fex *= (1 - Pn[:, None] - Pn[None, :] + Pboth) / (1 - 1.0 / q) ** 2
            fmod *= 1 + (q / (q + 1.0)) / (q - 1.0) ** 2
            fsingle *= (1 - Pn) / (1 - 1.0 / q)
        pp = p[:, None] * p[None, :]
        off = ~np.eye(M, dtype=bool)
        tot_ex += (pp * fex)[off].sum(); tot_mod += (pp * fmod).sum(); tot_p += (p * fsingle).sum(); tot_p2 += ((p * fsingle) ** 2).sum()
    n = len(kgrid)
    return tot_ex / n, tot_mod / n, tot_p / n, tot_p2 / n
kgrid = [int(k) | 1 for k in np.linspace(0.95 * XC, 1.05 * XC, 21)]
kgrid = [k if k % 4 == 1 else k + 2 for k in kgrid]
for w, (name, a) in enumerate(WIN):
    for fi in (0, 1, 2, 24):
        c = CORES[fi // 2]; s = 1 if fi % 2 == 0 else -1
        ex, mod, pm, p2 = pair_sum(c, s, a, kgrid)
        n = C[:, w, fi]; h = Hm[:, w, fi]
        print(f"{name:5s} c={c:3d} s={s:+d}: HL pair sum exact {ex:8.2f} | k-cond model {mod:8.2f} (famp E[HL^2] {np.mean(h*h):8.2f}) | measured E[n^2-n] {np.mean(n*n-n):8.2f} | mean {pm:6.2f} (meas {n.mean():6.2f}) sum p^2 {p2:5.2f}")
