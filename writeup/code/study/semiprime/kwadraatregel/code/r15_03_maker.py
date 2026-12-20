"""Idee 3: modelselectie op de maker. Hypothesen voor het generatieproces, ML-parameters, AIC."""
import math, sys, time
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, priemen
t0 = time.time()
rows = [(p, q) for n, p, q, f, b in rijen_pqfb()]
P = [p for p in priemen(1000) if p > 2]
paren = [(p, q) for i, p in enumerate(P) for q in P[i+1:]]
def loglik_uniform(S):
    S = set(S)
    return -7*math.log(len(S)) if all(r in S for r in rows) else -math.inf
res = {}
# H1: eerste N oneven priemen
best = max(((loglik_uniform([(p, q) for (p, q) in paren if q <= P[N-1]]), N) for N in range(2, 60)), key=lambda t: t[0]); res["H1 paren uit eerste N priemen"] = best
# H5: pq <= M
best = max(((loglik_uniform([(p, q) for (p, q) in paren if p*q <= M]), M) for M in range(15, 2000)), key=lambda t: t[0]); res["H5 paren met pq ≤ M"] = best
# H2: q/p <= R en pq <= M? één parameter: q/p<=R binnen eerste 8 priemen (anders onbegrensd) -> twee parameters (R, N)
best = max(((loglik_uniform([(p, q) for (p, q) in paren if q <= P[N-1] and q <= R*p]), (round(R, 2), N)) for N in range(2, 30) for R in [1.5+0.1*j for j in range(60)]), key=lambda t: t[0]); res["H2 q/p ≤ R binnen eerste N priemen (2 par.)"] = best
# H3: b <= B binnen eerste N
best = max(((loglik_uniform([(p, q) for (p, q) in paren if q <= P[N-1] and (q-p)//2 <= B]), (B, N)) for N in range(2, 30) for B in range(1, 30)), key=lambda t: t[0]); res["H3 b ≤ B binnen eerste N priemen (2 par.)"] = best
# H6: f <= F en b <= B (2 par.)
best = max(((loglik_uniform([(p, q) for (p, q) in paren if (p+q)//2 <= F and (q-p)//2 <= B]), (F, B)) for F in range(4, 60) for B in range(1, 30)), key=lambda t: t[0]); res["H6 f ≤ F en b ≤ B (2 par.)"] = best
# H4: kies f, neem kleinste b
def kleinste_b(f):
    for b in range(1, f-2):
        if (f-b) in Pset and (f+b) in Pset: return b
Pset = set(P)
h4 = all(kleinste_b((p+q)//2) == (q-p)//2 for p, q in rows)
print("hypothese: maximale log-aannemelijkheid, parameter(s), AIC = 2k − 2 lnL")
for naam, (ll, par) in sorted(res.items(), key=lambda t: -t[1][0]):
    k = 2 if "2 par" in naam else 1
    print(f"  {naam:48s} lnL = {ll:8.3f}  par = {par}  AIC = {2*k - 2*ll:7.2f}")
print(f"  H4 'kies f, kleinste b': consistent met alle rijen? {h4} -> " + ("" if h4 else "verworpen (bv. f=8: kleinste b=3 geeft (5,11), de maker koos (3,13))"))
# voorspelling onder beste 1-parametermodel en beste 2-parametermodel
for naam in ["H5 paren met pq ≤ M", "H6 f ≤ F en b ≤ B (2 par.)"]:
    ll, par = res[naam]
    if "H5" in naam: S = [(p, q) for (p, q) in paren if p*q <= par]
    else: S = [(p, q) for (p, q) in paren if (p+q)//2 <= par[0] and (q-p)//2 <= par[1]]
    rest = [r for r in S if r not in rows]
    print(f"  voorspelling achtste rij onder {naam}: {len(rest)} kandidaten, elk kans {1/len(rest):.3f}; bv. {[(p*p*q*q, (p+q)//2) for p, q in rest[:6]]}")
print(f"tijd {time.time()-t0:.1f}s")
