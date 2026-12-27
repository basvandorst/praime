# h241: exact norms of the m=1 passage weight G_ell(j) = sum_{x=1..ell} e(-jx/k)
# over j coprime to k.  Exact Parseval cross-check (P3) in integers.
import math, json
from math import gcd, sin, pi, log

def Gabs(j, k, ell):
    # |sum_{x=1..ell} e(-jx/k)| = |sin(pi*j*ell/k)/sin(pi*j/k)|
    s = sin(pi * j / k)
    return abs(sin(pi * j * ell / k) / s)

out = {}
for k in (37, 101, 211):
    for mult in (2, 10, 100):
        ell = mult * k
        vals = [Gabs(j, k, ell) for j in range(1, k) if gcd(j, k) == 1]
        l1 = sum(vals); l2 = math.sqrt(sum(v * v for v in vals))
        # exact Parseval over ALL residues: sum_j |G|^2 = k * sum_rho n_rho^2
        n = [0] * k
        for x in range(1, ell + 1):
            n[x % k] += 1
        pars_exact = k * sum(c * c for c in n)          # integer
        allv = [float(ell)] + [Gabs(j, k, ell) for j in range(1, k)]
        pars_num = sum(v * v for v in allv)
        out[f"k{k}_ell{mult}k"] = dict(
            k=k, ell=ell, c2=l2 / k, l1_over_l2=l1 / l2,
            lnk=log(k), ratio_over_lnk=(l1 / l2) / log(k),
            parseval_exact=pars_exact, parseval_num=pars_num,
            parseval_relerr=abs(pars_exact - pars_num) / pars_exact)
        r = out[f"k{k}_ell{mult}k"]
        print(f"k={k:4d} ell={mult:3d}k  c2={r['c2']:.4f}  l1/l2={r['l1_over_l2']:.3f}"
              f"  /ln k={r['ratio_over_lnk']:.3f}  Parseval relerr={r['parseval_relerr']:.2e}")

# P4: the budget.  K_0 = 1.1447 Y^(1/6), k_1 = 0.44 Y^(1/12).
print()
c2s = [out[f"k{k}_ell10k"]["c2"] for k in (37, 101, 211)]
c2 = sum(c2s) / len(c2s)
print("mean c2 (ell = 10k) =", round(c2, 4))
bud = {}
for Y in (1e8, 1e10, 1e12):
    K0 = 1.1447 * Y ** (1 / 6.); k1 = 0.44 * Y ** (1 / 12.)
    tot = c2 * (K0 ** 2 - k1 ** 2) / 2
    bud[f"{Y:.0e}"] = dict(K0=K0, k1=k1, total=tot,
                           over_Y13=tot / Y ** (1 / 3.),
                           over_mu=tot / (0.48 * Y ** (1 / 3.)))
    print(f"Y={Y:.0e}  K0={K0:7.2f} k1={k1:6.2f}  sum_k c2*k = {tot:.4g}"
          f" = {tot / Y**(1/3.):.4f} Y^(1/3) = {tot / (0.48 * Y**(1/3.)):.3f} mu_block")
json.dump(dict(norms=out, budget=bud, c2_mean=c2), open("norms.json", "w"), indent=1)
