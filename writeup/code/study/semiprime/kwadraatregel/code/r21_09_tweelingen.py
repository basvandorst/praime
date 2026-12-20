"""Ronde 21, idee 9: tweelingen (m, m+2) in het veld (a, b): Δa, Δb, afstand, Δθ, (p, p')-combinaties, puzzelrijen."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = semipriemen(LIM); idx = {m: (p, q) for m, p, q in S}
def ab(p, q): return (p + q) // 2, (q - p) // 2
def theta(p, q): return 0.5 * math.log(q / p)
tw = [(m, idx[m], idx[m + 2]) for m, p, q in S if (m + 2) in idx]
P(f"oneven semipriemen ≤ {LIM}: {len(S)}; tweelingen (m, m+2): {len(tw)}")
D = []
for m, (p, q), (p2, q2) in tw:
    a, b = ab(p, q); a2, b2 = ab(p2, q2)
    D.append((math.hypot(a2 - a, b2 - b), a2 - a, b2 - b, m, p, q, p2, q2))
D.sort()
P("\ndichtste tweelingen in (a, b) (afstand, Δa, Δb, m = p·q, m+2 = p'·q'):")
for d, da, db, m, p, q, p2, q2 in D[:12]:
    P(f"  {d:8.2f}  Δa={da:+6d} Δb={db:+6d}   {m} = {p}·{q}, {m+2} = {p2}·{q2}   θ {theta(p,q):.3f} → {theta(p2,q2):.3f}")
P("verste:")
for d, da, db, m, p, q, p2, q2 in D[-3:]:
    P(f"  {d:8.1f}  Δa={da:+7d} Δb={db:+7d}   {m} = {p}·{q}, {m+2} = {p2}·{q2}")
# afstandsverdeling
ds = [x[0] for x in D]; ds.sort()
def kw(f): return ds[min(len(ds)-1, int(f*len(ds)))]
P(f"\nafstand: mediaan {kw(0.5):.0f}, kwartielen {kw(0.25):.0f}/{kw(0.75):.0f}, min {ds[0]:.2f}, max {ds[-1]:.0f}; aandeel < 10: {sum(1 for d in ds if d < 10)/len(ds):.4f}, < 100: {sum(1 for d in ds if d < 100)/len(ds):.3f}")
# Δa en Δb afzonderlijk: omdat a² − b² = m en a'² − b'² = m + 2: (a'−a)(a'+a) − (b'−b)(b'+b) = 2
P("identiteit: (a'−a)(a'+a) − (b'−b)(b'+b) = 2 voor elke tweeling; Δa = Δb komt alleen voor als Δa·(2a + 2b + 2Δa) ... controle:")
same = sum(1 for x in D if x[1] == x[2]); P(f"  Δa = Δb: {same}; Δa = −Δb: {sum(1 for x in D if x[1] == -x[2])}; |Δa| ≤ 1: {sum(1 for x in D if abs(x[1]) <= 1)}")
# Δθ tegen generieke opeenvolgende paren
def dth(p, q, p2, q2): return theta(p2, q2) - theta(p, q)
dt_tw = sorted(dth(p, q, p2, q2) for _, (p, q), (p2, q2) in tw)
dt_gen = sorted(dth(S[i][1], S[i][2], S[i+1][1], S[i+1][2]) for i in range(len(S) - 1))
def q_(l, f): return l[min(len(l)-1, int(f*len(l)))]
P(f"\nΔθ tweelingen: mediaan |Δθ| {sorted(abs(x) for x in dt_tw)[len(dt_tw)//2]:.3f}, 95 % binnen ±{sorted(abs(x) for x in dt_tw)[int(0.95*len(dt_tw))]:.2f}, aandeel |Δθ| < 0,1: {sum(1 for x in dt_tw if abs(x) < 0.1)/len(dt_tw):.4f}")
P(f"Δθ generiek opeenvolgend: mediaan |Δθ| {sorted(abs(x) for x in dt_gen)[len(dt_gen)//2]:.3f}, 95 % binnen ±{sorted(abs(x) for x in dt_gen)[int(0.95*len(dt_gen))]:.2f}, aandeel |Δθ| < 0,1: {sum(1 for x in dt_gen if abs(x) < 0.1)/len(dt_gen):.4f}")
# (p, p') combinaties: welke liggen het dichtst
from collections import defaultdict
comb = defaultdict(list)
def kl(p): return p if p < 17 else 17
for d, da, db, m, p, q, p2, q2 in D: comb[(kl(p), kl(p2))].append(d)
P("\n(p, p')-klassen (17 = ≥ 17): aantal, mediaanafstand, aandeel van tweelingen:")
for k in sorted(comb, key=lambda k: -len(comb[k]))[:14]:
    l = sorted(comb[k]); P(f"  {k}: {len(l):5d}  mediaan {l[len(l)//2]:8.0f}  min {l[0]:.1f}  ({len(l)/len(D):.3f})")
P(f"  diagonaal p = p' (zelfde kleinste priem): {sum(1 for x in D if x[4] == x[6])} (verboden: 3q en 3q' ≥ 6 uiteen; algemeen p | 2 ⇒ onmogelijk)")
# gebalanceerde tweelingen: beide θ < 1
bal = [x for x in D if theta(x[4], x[5]) < 1 and theta(x[6], x[7]) < 1]
P(f"  beide gebalanceerd (θ < 1): {len(bal)} ({len(bal)/len(D):.4f}); beide θ < 0,5: {sum(1 for x in D if theta(x[4],x[5])<0.5 and theta(x[6],x[7])<0.5)}")
# puzzelrijen
RIJ = [15, 21, 39, 65, 91, 115, 209]
P("\npuzzelrijen:")
for m in RIJ:
    buren = [(m + e) for e in (-2, 2) if (m + e) in idx]
    s = f"  {m} = {idx[m][0]}·{idx[m][1]}: tweelingbuur " + (", ".join(f"{n} = {idx[n][0]}·{idx[n][1]}" for n in buren) if buren else "geen (m−2 en m+2 zijn geen semipriem)")
    for n in buren:
        a, b = ab(*idx[m]); a2, b2 = ab(*idx[n]); s += f"; Δ(a,b) = ({a2-a:+d},{b2-b:+d}), afstand {math.hypot(a2-a,b2-b):.2f}"
    P(s)
P(f"  planclaim '15 (15, ?)': 15 heeft géén tweeling (13 en 17 zijn priem); alleen 91 zit in een tweeling (91, 93), en in de reeks 91, 93, 95.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'r21_09.txt'), 'w').write('\n'.join(out) + '\n')
