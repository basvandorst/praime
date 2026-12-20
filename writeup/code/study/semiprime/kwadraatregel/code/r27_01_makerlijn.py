"""Ronde 27, idee 1: de makerlijn ln f = alpha ln n + beta (26.1) als voorspeller en als toeval.
Fit op de 5 makerrijen en op 7; voorspelling voor 1225, 3025, 3249 en de 91 controlegetallen (pq)^2, p<q<50, tegen ceil(n^1/4).
Toevalstoets: 10^5 willekeurige vijftallen (en zeventallen) oneven semipriemen m <= 230: verdeling van |rho| in (ln n, ln f); idem vijftallen met d = 0."""
import sys, math, time, random
sys.path.insert(0, 'code')
from r14_common import RIJEN, controle, rijen_pqfb, priemen
from r19_common import corr
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
L = math.log
def fit(rows):
    X = [L(n) for n, f in rows]; Y = [L(f) for n, f in rows]
    n = len(X); mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    a = sxy/sxx; b = my - a*mx
    return a, b, corr(X, Y)
def c4(n): r = math.isqrt(math.isqrt(n)); return r if r**4 == n else r + 1
def pred(a, b, n): return round(math.exp(b) * n**a)
pr("# Ronde 27 idee 1: makerlijn ln f = alpha ln n + beta; fit, voorspellingen, toevalstoets")
M5 = RIJEN[:5]; M7 = RIJEN
for naam, rows in (("5 makerrijen", M5), ("7 rijen", M7)):
    a, b, r = fit(rows)
    pr(f"\n{naam}: alpha = {a:.6f}, beta = {b:.6f} (e^beta = {math.exp(b):.5f}), |rho| = {r:.5f}; theorie: alpha = 1/4, beta = ln cosh theta (0,03-0,27 voor de rijen)")
    res = []
    for n, f in rows: res.append(f"{n}->{pred(a,b,n)} (echt {f})")
    pr("  terugvoorspelling eigen rijen: " + ", ".join(res) + f"; raak {sum(pred(a,b,n)==f for n,f in rows)}/{len(rows)}; ceil(n^1/4) raak {sum(c4(n)==f for n,f in rows)}/{len(rows)}")
    for n, f, lab in ((1225, 6, "35=5*7"), (3025, 8, "55=5*11"), (3249, 11, "57=3*19"), (11025, 'n.v.t.', "105=3*5*7")):
        pr(f"  voorspelling n = {n} ({lab}): lijn {pred(a,b,n)}, ceil(n^1/4) {c4(n)}, echt {f}")
    C = controle(50)
    hit_l = sum(pred(a,b,n) == f for n, p, q, f, bb in C); hit_c = sum(c4(n) == f for n, p, q, f, bb in C)
    err_l = sorted(abs(pred(a,b,n) - f) for n, p, q, f, bb in C); err_c = sorted(abs(c4(n) - f) for n, p, q, f, bb in C)
    pr(f"  91 controlegetallen (p<q<50): lijn raak {hit_l}/91 (mediane fout {err_l[45]}, max {err_l[-1]}), ceil(n^1/4) raak {hit_c}/91 (mediane fout {err_c[45]}, max {err_c[-1]})")
    # per theta-klasse
    kl = {}
    for n, p, q, f, bb in C:
        th = 0.5*L(q/p); k = 'theta<0,5' if th < 0.5 else ('0,5-1' if th < 1 else '>=1')
        kl.setdefault(k, [0,0,0]); kl[k][0] += 1; kl[k][1] += pred(a,b,n)==f; kl[k][2] += c4(n)==f
    pr("  per theta-klasse (aantal, lijn raak, ceil raak): " + "; ".join(f"{k}: {v[0]}, {v[1]}, {v[2]}" for k, v in sorted(kl.items())))
# toevalstoets
P = [p for p in priemen(230//3+1) if p > 2]
S = sorted(p*q for i, p in enumerate(P) for q in P[i+1:] if p*q <= 230)
def fb(m):
    for p in P:
        if m % p == 0: return p, m//p
pts = {}
for m in S:
    p, q = fb(m); f = (p+q)//2; pts[m] = (L(m*m), L(f), f == c4(m*m))
r5 = fit(M5)[2]; r7 = fit(M7)[2]
rnd = random.Random(27)
def rho_of(ms): return abs(corr([pts[m][0] for m in ms], [pts[m][1] for m in ms]))
NS = 100000
cnt5 = sum(rho_of(rnd.sample(S, 5)) >= r5 for _ in range(NS))
cnt7 = sum(rho_of(rnd.sample(S, 7)) >= r7 for _ in range(NS))
D0 = [m for m in S if pts[m][2]]
cnt5d = sum(rho_of(rnd.sample(D0, 5)) >= r5 for _ in range(NS))
# alle vijftallen uit de makerpool {3,5,7,13}: 6 paren, C(6,5) = 6 vijftallen
pool = [3*5, 3*7, 3*13, 5*7, 5*13, 7*13]
import itertools
rp = sorted(rho_of(list(c)) for c in itertools.combinations(pool, 5))
pr(f"\nToevalstoets: {len(S)} oneven semipriemen m <= 230 ({len(D0)} met d = 0); {NS} willekeurige trekkingen (zaad 27)")
pr(f"  P(|rho| >= {r5:.4f} | 5 willekeurige semipriemen) = {cnt5/NS:.4f}; P(|rho| >= {r7:.4f} | 7 willekeurige) = {cnt7/NS:.4f}; P(|rho| >= {r5:.4f} | 5 met d = 0) = {cnt5d/NS:.4f}")
pr(f"  de 6 vijftallen uit de makerpool {{3,5,7,13}}: |rho| = {', '.join(f'{x:.4f}' for x in rp)} (maker = de keuze zonder 35: {r5:.4f})")
# verdeling van |rho| voor willekeurige vijftallen
rs = sorted(rho_of(rnd.sample(S, 5)) for _ in range(20000))
pr(f"  kwantielen |rho| willekeurige vijftallen 10/25/50/75/90/95/99 %: " + ", ".join(f"{rs[int(0.01*k*len(rs))]:.3f}" for k in (10,25,50,75,90,95,99)))
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r27_01.txt', 'w').write('\n'.join(out) + '\n')
