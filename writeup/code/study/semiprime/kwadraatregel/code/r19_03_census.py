"""Ronde 19, idee 3: census van as-paren (X(a,b), Y(a,b)) uit een grammatica zonder m; |rho| en strookbreedte op de eerste 100 (op m)
en op alle 13861; tautologie-toets: residu van Y op X mag niet (bijna) een functie van m alleen zijn."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
D = veld(); Dm = sorted(D, key=lambda r: r[2]); S100 = Dm[:101]; S = semipriemen(300000)
S1000 = [((p+q)//2, (q-p)//2, m, p, q, 0) for m, p, q in S[:1001]]
# grammatica: (naam, functie(a,b), complexiteit = aantal symbolen)
L = math.log; SQ = math.sqrt
E = [
 ('b', lambda a,b: b, 1), ('a', lambda a,b: a, 1), ('p=a-b', lambda a,b: a-b, 3), ('q=a+b', lambda a,b: a+b, 3),
 ('b^2', lambda a,b: b*b, 2), ('a^2', lambda a,b: a*a, 2), ('p^2', lambda a,b: (a-b)**2, 4), ('q^2', lambda a,b: (a+b)**2, 4),
 ('b^3', lambda a,b: b**3, 2), ('a^3', lambda a,b: a**3, 2), ('sqrt b', lambda a,b: SQ(b), 2), ('sqrt a', lambda a,b: SQ(a), 2),
 ('ln b', lambda a,b: L(b), 2), ('ln a', lambda a,b: L(a), 2), ('ln p', lambda a,b: L(a-b), 4), ('ln q', lambda a,b: L(a+b), 4),
 ('ab', lambda a,b: a*b, 3), ('a^2+b^2', lambda a,b: a*a+b*b, 5), ('a/b', lambda a,b: a/b, 3), ('b/a', lambda a,b: b/a, 3),
 ('q/p', lambda a,b: (a+b)/(a-b), 7), ('ln(q/p)', lambda a,b: L((a+b)/(a-b)), 8), ('a^2/b', lambda a,b: a*a/b, 4), ('b^2/a', lambda a,b: b*b/a, 4),
 ('a-b^2', lambda a,b: a-b*b, 4), ('2ab', lambda a,b: 2*a*b, 4), ('sqrt(ab)', lambda a,b: SQ(a*b), 4), ('1/b', lambda a,b: 1/b, 3), ('1/a', lambda a,b: 1/a, 3),
 ('a^4', lambda a,b: a**4, 2), ('b^4', lambda a,b: b**4, 2), ('p*q^2', lambda a,b: (a-b)*(a+b)**2, 7), ('a^2 b', lambda a,b: a*a*b, 4),
 ('exp(b/a)', lambda a,b: math.exp(b/a), 5), ('a ln a', lambda a,b: a*L(a), 4), ('b ln b', lambda a,b: b*L(b) if b > 0 else 0, 4),
 ('a+b^2', lambda a,b: a+b*b, 4), ('a^2-a', lambda a,b: a*a-a, 4), ('b^2+b', lambda a,b: b*b+b, 4), ('(a-b)^2+(a+b)', lambda a,b: (a-b)**2+(a+b), 9),
]
def ev(f, rows): return [f(r[0], r[1]) for r in rows]
def taut(X, Y, M):
    """residu van Y op X (lineair) tegen m: |corr| en spearman-achtige maat; 1 = residu is functie van m (tautologie y = x + m)."""
    n = len(X); mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    if sxx == 0: return 1.0
    sl = sxy/sxx; R = [y - my - sl*(x-mx) for x, y in zip(X, Y)]
    # rang-correlatie van residu met m
    def ranks(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0]*len(v)
        for k, i in enumerate(o): r[i] = k
        return r
    return abs(corr(ranks(R), ranks(M)))
import random
rng = random.Random(19)
def shuffled(rows):
    bs = [r[1] for r in rows]; rng.shuffle(bs); return [(r[0], b, r[2]) for r, b in zip(rows, bs)]
SH100 = shuffled(S100); SH1000 = shuffled(S1000)
res = []
for i, (nx, fx, cx) in enumerate(E):
    for j, (ny, fy, cy) in enumerate(E):
        if i == j: continue
        X = ev(fx, S100); Y = ev(fy, S100); M = [r[2] for r in S100]
        try:
            w, r = band(list(zip(X, Y)))
        except Exception: continue
        if r != r: continue
        tt = taut(X, Y, M)
        try:
            rsh = max(band(list(zip(ev(fx, SH100), ev(fy, SH100))))[1], band(list(zip(ev(fx, SH1000), ev(fy, SH1000))))[1])
        except Exception: rsh = 1.0
        if rsh != rsh: rsh = 1.0
        X2 = ev(fx, S1000); Y2 = ev(fy, S1000); w2, r2 = band(list(zip(X2, Y2)))
        X3 = ev(fx, D); Y3 = ev(fy, D); w3, r3 = band(list(zip(X3, Y3)))
        res.append((nx, ny, cx+cy, w, r, tt, w2, r2, w3, r3, rsh))
alle = res
res = [t for t in alle if t[10] < 0.5]
pr(f"Schud-filter: b's willekeurig herverdeeld over de rijen (eerste 100 en eerste 1000); paren die dan nog |rho| >= 0,5 houden zijn structureel")
pr(f"(beide assen hangen van dezelfde variabele af, bv. (a^2, a^2-a) of (a+b^2, b^2+b)) en vallen af: {len(alle)-len(res)} van {len(alle)} paren verwijderd.")
pr(f"{len(alle)} geordende as-paren uit {len(E)} uitdrukkingen. Kolommen: X, Y, complexiteit, eerste-100: w |rho| tautologie-maat (rangcorr residu~m), eerste-1000 semipriemen: w |rho|, veld 13861: w |rho|")
pr("Tautologie: paren met rangcorr(residu, m) > 0,95 (de 'lijn' is dan y = x + f(m), bv. (b^2,a^2) zelf!) worden apart gemeld; (b^2,a^2) is de referentie.")
def tabel(titel, lst, n=25):
    pr(f"\n-- {titel}")
    for t in lst[:n]:
        pr(f"   X={t[0]:<14} Y={t[1]:<14} cx+cy={t[2]:>2}  100: w={t[3]:.5f} rho={t[4]:.5f} taut={t[5]:.2f} schud={t[10]:.2f}   1000: w={t[6]:.5f} rho={t[7]:.5f}   veld: w={t[8]:.4f} rho={t[9]:.4f}")
tabel("Top 25 op |rho| (eerste 100 op m)", sorted(res, key=lambda t: -t[4]))
tabel("Top 25 op kleinste w (eerste 100 op m), alleen |rho| > 0,9", sorted([t for t in res if t[4] > 0.9], key=lambda t: t[3]))
tabel("Top 25 op |rho| op de eerste 1000 semipriemen", sorted(res, key=lambda t: -t[7]))
tabel("Top 15 op |rho| op het hele veld 13861 (ongeordend)", sorted(res, key=lambda t: -t[9]), 15)
# Pareto-front: complexiteit tegen beste |rho| (eerste 100) met taut < 0.95 en met taut >= 0.95 apart
pr("\n-- Pareto: per complexiteit de beste |rho| en kleinste w (eerste 100), uitgesplitst naar tautologie-maat")
for lbl, cond in (("niet-tautologisch (taut<0,95)", lambda t: t[5] < 0.95), ("tautologisch (taut>=0,95: residu = functie van m)", lambda t: t[5] >= 0.95)):
    pr(f"   {lbl}:")
    best = {}
    for t in res:
        if cond(t) and (t[2] not in best or t[4] > best[t[2]][4]): best[t[2]] = t
    for c in sorted(best):
        t = best[c]; pr(f"     complexiteit {c:>2}: beste rho {t[4]:.5f} w={t[3]:.5f}  X={t[0]} Y={t[1]}")
ref = [t for t in res if t[0]=='b^2' and t[1]=='a^2'][0]
pr(f"\nReferentie (b^2,a^2): 100: w={ref[3]:.5f} rho={ref[4]:.5f} taut={ref[5]:.2f}; 1000: w={ref[6]:.5f} rho={ref[7]:.6f}; veld rho={ref[9]:.4f}")
beter = [t for t in res if t[4] > ref[4] and t[5] < 0.95]
pr(f"Paren met hogere |rho| dan (b^2,a^2) op de eerste 100 en niet-tautologisch: {len(beter)}; daarvan met complexiteit <= 4: {[ (t[0],t[1],round(t[4],5)) for t in beter if t[2] <= 4]}")
pr(f"rekentijd {time.time()-t0:.1f} s")
open('results/r19_03.txt', 'w').write('\n'.join(out) + '\n')
