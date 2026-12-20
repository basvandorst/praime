"""Ronde 20, idee 8: lagen van de variantie — semipriemtellingen in vensters H gesplitst naar kleinste priem p; varianties per laag, kruiscovarianties, priemvariantie op lengte H/p."""
import math, time, sys
t0 = time.time(); sys.path.insert(0, 'code')
from r14_common import zeef
LIM = 300000; LO = 100000
s = zeef(LIM)
spf = list(range(LIM + 1))
for p in range(2, math.isqrt(LIM) + 1):
    if spf[p] == p:
        for k in range(p*p, LIM+1, p):
            if spf[k] == k: spf[k] = p
out = []
def P(*a):
    t = ' '.join(str(x) for x in a); print(t); out.append(t)
# laagindicator: laag(m) = p als m = p·q oneven semipriem met p < q, anders 0
laag = [0]*(LIM+1)
for m in range(9, LIM+1, 2):
    p = spf[m]
    if p == m: continue
    q = m // p
    if q != p and spf[q] == q: laag[m] = p
LAGEN = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]   # rest = 'groot'
def klasse(p):
    return p if p in LAGEN else (37 if p else 0)
KL = LAGEN + [37]
P(f"oneven semipriemen ≤ {LIM}: {sum(1 for m in range(LIM+1) if laag[m])}; venstergebied [{LO}, {LIM}]")
P("Lagen: kleinste priem p ∈ {3,5,…,31} en 'rest' (p ≥ 37)")
def stats(H):
    cnt = {k: [] for k in KL}; tot = []
    x = LO
    while x + H <= LIM:
        c = {k: 0 for k in KL}; t = 0
        for m in range(x | 1, x + H, 2):
            p = laag[m]
            if p: c[klasse(p)] += 1; t += 1
        for k in KL: cnt[k].append(c[k])
        tot.append(t); x += H
    return cnt, tot
def detrend(v):
    """verwijder de lineaire dichtheidsdrift over het venstergebied (kleinste kwadraten op de vensterindex); gemiddelde blijft."""
    n = len(v); mu = sum(v)/n
    if n < 3: return v[:]
    xm = (n-1)/2; sxx = sum((i-xm)**2 for i in range(n)); sxy = sum((i-xm)*(v[i]-mu) for i in range(n))
    b = sxy/sxx
    return [v[i] - b*(i-xm) for i in range(n)]
def var(v):
    v = detrend(v); n = len(v); mu = sum(v)/n; return mu, sum((x-mu)**2 for x in v)/(n-1)
def cov(u, v):
    u = detrend(u); v = detrend(v); n = len(u); mu = sum(u)/n; mv = sum(v)/n; return sum((a-mu)*(b-mv) for a, b in zip(u, v))/(n-1)
P("   (alle varianties en covarianties na verwijdering van de lineaire dichtheidsdrift over het venstergebied)")
P("\n1. Per venster H: totale variantie/gemiddelde, som van laagvarianties/gemiddelde (= 'onafhankelijke lagen'), en de som van alle kruiscovarianties")
P("   H     n    var/gem(tot)  Σvar_p/gem   2Σcov/gem   | var/gem per laag: 3     5     7     11    13    rest")
for H in (20, 50, 100, 200, 500, 1000, 2000, 5000):
    cnt, tot = stats(H)
    mu, vt = var(tot)
    sv = sum(var(cnt[k])[1] for k in KL)
    sc = 0.0
    for i, k in enumerate(KL):
        for k2 in KL[i+1:]: sc += 2*cov(cnt[k], cnt[k2])
    per = []
    for k in (3, 5, 7, 11, 13, 37):
        m_, v_ = var(cnt[k]); per.append(f"{v_/m_:.2f}" if m_ > 0 else "  -  ")
    P(f"  {H:5d} {len(tot):5d}   {vt/mu:8.3f}     {sv/mu:8.3f}    {sc/mu:8.3f}    | {'  '.join(per)}")
# 2. laag p als priemtelling op lengte H/p: vergelijk var/gem van laag 3 met priemen in vensters van lengte H/3 op [LO/3, LIM/3]
P("\n2. Laag p = priemen q in [x/p, (x+H)/p): var/gem van laag p tegen var/gem van de priemen in vensters van lengte H/p op hetzelfde q-gebied")
P("   H    p   var/gem laag   var/gem priemen(H/p)   Goldston–Montgomery 1 − ln(H/p)/ln(X/p)")
def prime_varmean(H, lo, hi):
    cnt = []; x = lo
    while x + H <= hi:
        cnt.append(sum(s[x:x+H])); x += H
    mu, v = var(cnt); return v/mu
for H in (100, 1000, 5000):
    cnt, tot = stats(H)
    for p in (3, 5, 7, 11, 13):
        m_, v_ = var(cnt[p])
        Hp = H // p
        if Hp < 2: continue
        pv = prime_varmean(Hp, LO//p, LIM//p)
        gm = 1 - math.log(H/p)/math.log(200000/p)
        P(f"  {H:5d}  {p:2d}   {v_/m_:8.3f}       {pv:8.3f}              {gm:.3f}")
# 3. covariantiematrix bij H = 1000 (genormeerd: corr)
H = 1000; cnt, tot = stats(H)
P(f"\n3. Correlatiematrix van de laagtellingen bij H = {H} ({len(tot)} vensters); verwachting bij onafhankelijkheid 0, bij 'één plek kan maar één laag zijn' ≈ −√(μ_i μ_j)/H")
hdr = "       " + "".join(f"{k if k < 37 else 'rest':>7}" for k in KL); P(hdr)
for k in KL:
    row = []
    for k2 in KL:
        v1 = var(cnt[k])[1]; v2 = var(cnt[k2])[1]
        row.append(cov(cnt[k], cnt[k2]) / math.sqrt(v1*v2) if v1 > 0 and v2 > 0 else float('nan'))
    P(f"  {k if k < 37 else 'rest':>4} " + "".join(f"{r:7.3f}" for r in row))
mus = {k: var(cnt[k])[0] for k in KL}
P(f"  gemiddelden per laag: " + ", ".join(f"{k if k<37 else 'rest'}: {mus[k]:.1f}" for k in KL))
P(f"  uitsluitingsmodel −√(μ3 μ5)/H·… : verwachte corr(3,5) ≈ {-mus[3]*mus[5]/H/math.sqrt(mus[3]*mus[5]):.3f} (multinomiaal), gemeten {cov(cnt[3],cnt[5])/math.sqrt(var(cnt[3])[1]*var(cnt[5])[1]):.3f}")
# 4. de 3-voud-koppeling: in een venster zijn de 3-vouden vast (H/6 oneven 3-vouden); laag 3 = aantal daarvan dat 3·priem is; andere lagen bezetten niet-3-vouden
P("\n4. Verklaring: laag 3 leeft op de oneven 3-vouden (H/6 per venster), alle andere lagen op de overige oneven getallen (H/3 per venster): de posities zijn disjunct en vast,")
P("   dus kruiscovarianties zijn alleen via de priemverdeling zelf; de sub-Poisson-ratio van elke laag is de priem-variantieratio op lengte H/p (Goldston–Montgomery, bekend).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r20_08.txt', 'w').write('\n'.join(out) + '\n')
