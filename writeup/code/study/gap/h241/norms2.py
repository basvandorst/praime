# h241, second pass: generic passage lengths (ell NOT a multiple of k).
# ell = a*k + b with b != 0; also the geometric value ell ~ 0.88 Y^(1/3)/k.
import math, json
from math import gcd, sin, pi, log
from fractions import Fraction

def Gabs(j, k, ell):
    return abs(sin(pi * j * ell / k) / sin(pi * j / k))

def norms(k, ell):
    vals = [Gabs(j, k, ell) for j in range(1, k) if gcd(j, k) == 1]
    l1 = sum(vals); l2 = math.sqrt(sum(v * v for v in vals))
    return l1, l2, max(vals)

out = {}
print("generic lengths (b = 1, 3, 7, 13 residues):")
for k in (37, 101, 211):
    for ell in (2*k+1, 10*k+3, 100*k+7, 1000*k+13):
        l1, l2, mx = norms(k, ell)
        # exact Parseval over all residues, integers
        n = [0]*k
        for x in range(1, ell+1): n[x % k] += 1
        pars = k*sum(c*c for c in n)
        allv = [float(ell)] + [Gabs(j, k, ell) for j in range(1, k)]
        rel = abs(pars - sum(v*v for v in allv))/pars
        out[f"k{k}_ell{ell}"] = dict(k=k, ell=ell, c2=l2/k, l1_over_l2=l1/l2,
            ratio_over_lnk=(l1/l2)/log(k), max_over_k=mx/k, parseval_relerr=rel)
        print(f"  k={k:4d} ell={ell:7d}  c2={l2/k:.4f}  l1/l2={l1/l2:6.3f}"
              f"  /ln k={(l1/l2)/log(k):.3f}  max|G|/k={mx/k:.3f}  Pars relerr={rel:.1e}")

print("\nat the true geometry  ell = round(0.88 Y^(1/3)/k),  k near K_0 and k_1:")
geo = {}
for Y in (1e8, 1e10, 1e12):
    K0 = 1.1447*Y**(1/6.); k1 = 0.44*Y**(1/12.)
    for lab, kk in (("k1", max(2, int(round(k1)))), ("mid", int(round(math.sqrt(k1*K0)))),
                    ("K0", int(round(K0)))):
        ell = int(round(0.88*Y**(1/3.)/kk))
        l1, l2, mx = norms(kk, ell)
        geo[f"{Y:.0e}_{lab}"] = dict(Y=Y, k=kk, ell=ell, c2=l2/kk, l1_over_l2=l1/l2,
                                     ratio_over_lnk=(l1/l2)/log(kk) if kk > 2 else None)
        print(f"  Y={Y:.0e} {lab:3s} k={kk:4d} ell={ell:8d}  c2={l2/kk:.4f}"
              f"  l1/l2={l1/l2:6.3f}  /ln k={(l1/l2)/log(kk):.3f}")

c2s = [v["c2"] for v in geo.values()]
c2 = sum(c2s)/len(c2s)
print(f"\nmean c2 over the true geometry = {c2:.4f}  (min {min(c2s):.4f}, max {max(c2s):.4f})")
bud = {}
for Y in (1e8, 1e10, 1e12):
    K0 = 1.1447*Y**(1/6.); k1 = 0.44*Y**(1/12.)
    tot = c2*(K0**2 - k1**2)/2
    bud[f"{Y:.0e}"] = dict(total=tot, over_Y13=tot/Y**(1/3.), over_mu=tot/(0.48*Y**(1/3.)))
    print(f"Y={Y:.0e}  sum_k c2*k = {tot:9.3f} = {tot/Y**(1/3.):.4f} Y^(1/3)"
          f" = {tot/(0.48*Y**(1/3.)):.3f} mu_block")
json.dump(dict(generic=out, geometry=geo, c2_mean=c2, budget=bud), open("norms2.json","w"), indent=1)
