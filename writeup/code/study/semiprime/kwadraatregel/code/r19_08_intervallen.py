"""Ronde 19, idee 8: oneven semipriemen ≤ 3·10⁵ in korte intervallen: variantie/gemiddelde, gatverdeling, tweelingen, langste reeksen."""
import math, time, sys, json
t0 = time.time(); sys.path.insert(0, 'code')
from r14_common import zeef
LIM = 300000
s = zeef(LIM)
# kleinste priemfactor-zeef voor semipriem-test
spf = list(range(LIM + 1))
for p in range(2, math.isqrt(LIM) + 1):
    if spf[p] == p:
        for k in range(p * p, LIM + 1, p):
            if spf[k] == k: spf[k] = p
def is_semi_odd(m):
    if m % 2 == 0 or m < 9: return False
    p = spf[m]
    if p == m: return False
    q = m // p
    return spf[q] == q and q != p   # p < q zoals in het veld (priemkwadraten uitgesloten)
S = [m for m in range(9, LIM + 1, 2) if is_semi_odd(m)]
PR = [p for p in range(3, LIM + 1) if s[p]]
out = []
def P(*a):
    t = ' '.join(str(x) for x in a); print(t); out.append(t)
P(f"oneven semipriemen ≤ {LIM}: {len(S)}; oneven priemen: {len(PR)}")
semi = bytearray(LIM + 1)
for m in S: semi[m] = 1
# 1. variantie/gemiddelde in vensters H over [10^5, 3·10^5] (dichtheid daar bijna constant)
P("\n1. Tellingen in disjuncte vensters [x, x+H) op [10^5, 3·10^5]: variantie/gemiddelde (Poisson = 1) voor semipriemen en priemen")
P("   H      n_vensters  semi: gem    var    var/gem   | priem: gem    var   var/gem")
def varmean(ind, H, lo=100000, hi=LIM):
    cnt = []
    x = lo
    while x + H <= hi:
        cnt.append(sum(ind[x:x+H])); x += H
    n = len(cnt); mu = sum(cnt) / n; var = sum((c - mu) ** 2 for c in cnt) / (n - 1)
    return n, mu, var
for H in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000):
    n, mu, var = varmean(semi, H); n2, mu2, var2 = varmean(s, H)
    P(f"  {H:5d}  {n:6d}       {mu:8.2f} {var:8.2f}  {var/mu:6.3f}   |  {mu2:8.2f} {var2:8.2f} {var2/mu2:6.3f}")
# 2. gatverdeling
P("\n2. Gaten tussen opeenvolgende oneven semipriemen (g = m' − m), frequentie en verwachting bij geheugenloze (geometrische) gaten met dezelfde dichtheid op oneven getallen")
gaps = [S[i+1] - S[i] for i in range(len(S) - 1)]
from collections import Counter
C = Counter(gaps); N = len(gaps)
rho = len(S) / (LIM / 2)   # dichtheid onder oneven getallen
P(f"  dichtheid onder oneven getallen ρ = {rho:.4f}; geometrisch: P(g = 2k) = ρ(1−ρ)^(k−1)")
P("   g   aantal   fractie   geometrisch   verhouding")
for g in range(2, 31, 2):
    k = g // 2; geo = rho * (1 - rho) ** (k - 1)
    P(f"  {g:3d}  {C[g]:6d}   {C[g]/N:.4f}    {geo:.4f}      {C[g]/N/geo:.3f}")
P(f"  gemiddeld gat {sum(gaps)/N:.3f} (geometrisch 2/ρ = {2/rho:.3f}); grootste gat {max(gaps)} bij m = {S[gaps.index(max(gaps))]}")
# mod 3-verklaring: g = 2 → een van m, m+2 is 0 mod 3 óf geen; tel per (m mod 3)
c3 = Counter((S[i] % 3, S[i+1] % 3) for i in range(len(S) - 1) if gaps[i] == 2)
P(f"  gat 2 per restklasse (m mod 3, m' mod 3): {dict(c3)}  (klasse (1,0)/(0,2): één van beide is 3·priem; (2,1): geen van beide deelbaar door 3)")
# 3. tweelingen tegen onafhankelijkheid
tw = sum(1 for m in S if m + 2 <= LIM and semi[m + 2])
P(f"\n3. Tweelingen (m, m+2) beide oneven semipriem: {tw}; onafhankelijkheid ρ²·(LIM/2) = {rho*rho*LIM/2:.0f}; verhouding {tw/(rho*rho*LIM/2):.3f}")
P(f"   P(m+2 semipriem | m semipriem) = {tw/len(S):.4f} tegen ρ = {rho:.4f}; per restklasse van m mod 3: " +
  ", ".join(f"{r}: {sum(1 for m in S if m%3==r and m+2<=LIM and semi[m+2])/sum(1 for m in S if m%3==r):.4f}" for r in (0, 1, 2)))
P(f"   priemtweelingen ter vergelijking: {sum(1 for p in PR if p+2<=LIM and s[p+2])} tegen onafhankelijk {len(PR)**2/(LIM/2):.0f} (verhouding {sum(1 for p in PR if p+2<=LIM and s[p+2])/(len(PR)**2/(LIM/2)):.3f}; HL-constante 2C₂ = 1,32)")
# 4. langste reeksen opeenvolgende oneven semipriemen
P("\n4. Reeksen van opeenvolgende oneven getallen die alle semipriem zijn")
runs = Counter(); best = []; i = 0
while i < len(S):
    j = i
    while j + 1 < len(S) and S[j+1] - S[j] == 2: j += 1
    L = j - i + 1; runs[L] += 1
    if L >= 4: best.append((L, S[i]))
    i = j + 1
P("   lengte: aantal → " + ", ".join(f"{L}: {runs[L]}" for L in sorted(runs)))
P(f"   verwachting bij onafhankelijkheid voor lengte L (aantal maximale reeksen ≈ (LIM/2)·ρ^L(1−ρ)²): " + ", ".join(f"{L}: {LIM/2*rho**L*(1-rho)**2:.0f}" for L in range(1, 7)))
Lmax = max(runs)
P(f"   langste reeks: {Lmax}; voorbeelden: " + "; ".join(f"{m}..{m+2*(L-1)} ({', '.join(str(x)+'='+str(spf[x])+'·'+str(x//spf[x]) for x in range(m, m+2*L, 2))})" for L, m in best if L == Lmax)[:600])
P(f"   reeksen van lengte ≥ 4: {sum(v for L, v in runs.items() if L >= 4)}; eerste: {min(m for L, m in best)}")
P(f"   bovengrens: in 5 opeenvolgende oneven getallen is er één veelvoud van 5 (moet 5·priem zijn) en ≥ 1 van 3; reeksen ≥ 6 vereisen twee 3·priem én één 5·priem én ... — gemeten maximum {Lmax}")
# puzzelrijen
PUZ = [15, 21, 39, 65, 91, 115, 209]
P("\n5. Puzzelrijen: buren en reekslengte")
for m in PUZ:
    lo = m
    while lo - 2 >= 9 and semi[lo - 2]: lo -= 2
    hi = m
    while hi + 2 <= LIM and semi[hi + 2]: hi += 2
    P(f"   m = {m}: reeks {lo}..{hi} lengte {(hi-lo)//2+1}; gat links {m - max(x for x in S if x < m) if m > 15 else '-'}, rechts {min(x for x in S if x > m) - m}")
P(f"\nBekende theorie: Landau π₂(x) ~ x ln ln x/ln x; de variantie-ratio en de gat/reeks-statistiek van semipriemen zijn hier gemeten, niet uit literatuur. rekentijd {time.time()-t0:.1f} s")
open('results/r19_08.txt', 'w').write('\n'.join(out) + '\n')
