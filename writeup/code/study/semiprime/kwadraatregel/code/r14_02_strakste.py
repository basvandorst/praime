"""Idee 2: F(m) = (u+v)/2 strakste delerpaar als functie op alle m; spreidingsnotatie (F,B).
(a) verdeling van F(m)-sqrt(m) tot 10^6; (b) drie-paringen-regel voor vermenigvuldigen; (c) kosten optellen."""
import math, sys, time, random
from array import array
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import RIJEN, ontbind_semipriem, zeef

N = 10**6
t0 = time.time()
ld = array('I', [1]) * (N + 1)
for d in range(2, math.isqrt(N) + 1):
    for m in range(d*d, N+1, d): ld[m] = d
def F2(m): return ld[m] + m // ld[m]   # 2F(m)
s = zeef(N)

# (a) overschot E(m) = F(m) - sqrt m
tot = 0.0; totc = 0.0; nc = 0; maxE = (0, 0); cnt_small = 0
decade = {}
for m in range(2, N+1):
    E = F2(m)/2 - math.sqrt(m)
    tot += E
    if not s[m]:
        totc += E; nc += 1
        if E > maxE[0]: maxE = (E, m)
    k = len(str(m)); decade.setdefault(k, [0.0, 0, 0.0]); decade[k][0] += E; decade[k][1] += 1; decade[k][2] += E*E
print("(a) overschot E(m) = F(m)-sqrt(m):")
print(f"  gemiddelde over alle m<=N: {tot/(N-1):.1f} (gedomineerd door priemgetallen, E=(m+1)/2-sqrt m); over samengestelde: {totc/nc:.1f} (gedomineerd door 2*priem)")
import statistics
for k in range(2, 7):
    lo, hi = 10**(k-1), 10**k - 1
    Es = sorted(F2(m)/2 - math.sqrt(m) for m in range(lo, hi+1) if not s[m])
    rel = sorted((F2(m)/2 - math.sqrt(m))/math.sqrt(m) for m in range(lo, hi+1) if not s[m])
    q = lambda L, a: L[int(a*(len(L)-1))]
    print(f"  {k} cijfers, samengesteld: mediaan E {q(Es,.5):8.2f}, kwartielen {q(Es,.25):.2f}/{q(Es,.75):.2f}; mediaan E/sqrt m {q(rel,.5):.3f}; fractie E<1: {sum(1 for e in Es if e<1)/len(Es):.3f}")
# fractie met E < 1 (kwadraat-achtig), en E van samengestelde onder 1
fr1 = sum(1 for m in range(2, N+1) if not s[m] and F2(m)/2 - math.sqrt(m) < 1) / nc
print(f"  fractie samengestelde m met overschot < 1: {fr1:.3f}")
print("  puzzelrijen (m=sqrt n): " + ", ".join(f"{math.isqrt(n)}:{F2(math.isqrt(n))/2 - math.sqrt(math.isqrt(n)):.2f}" for n, f in RIJEN))

# (b) drie-paringen-regel
random.seed(1)
hits = 0; trials = 0; voorbeelden = []
for _ in range(20000):
    m1 = random.randrange(2, 1000); m2 = random.randrange(2, 1000)
    u1, v1 = ld[m1], m1 // ld[m1]; u2, v2 = ld[m2], m2 // ld[m2]
    m = m1 * m2
    kandidaten = [(u1*u2, v1*v2), (u1*v2, v1*u2), (u1*v1, u2*v2)]
    best = min(kandidaten, key=lambda t: abs(t[0]-t[1]))
    echt = (ld[m], m // ld[m])
    trials += 1
    if min(best) == min(echt): hits += 1
    elif len(voorbeelden) < 3: voorbeelden.append((m1, m2, best, echt))
print(f"(b) spreidingsnotatie: strakste paar van m1*m2 is een van de drie paringen in {hits/trials*100:.1f}% ({hits}/{trials}); tegenvoorbeelden: {voorbeelden}")
# alleen semipriemen (de puzzelwereld)
hits = trials = 0
sp = [m for m in range(6, 1000) if ld[m] > 1 and s[ld[m]] and s[m // ld[m]]]
for _ in range(20000):
    m1, m2 = random.choice(sp), random.choice(sp)
    u1, v1 = ld[m1], m1 // ld[m1]; u2, v2 = ld[m2], m2 // ld[m2]; m = m1*m2
    kandidaten = [(u1*u2, v1*v2), (u1*v2, v1*u2), (u1*v1, u2*v2)]
    best = min(kandidaten, key=lambda t: abs(t[0]-t[1])); trials += 1
    hits += (min(best) == min((ld[m], m // ld[m])))
print(f"    voor semipriemen m1, m2 met alleen de drie 2-2-paringen: {hits/trials*100:.1f}% (de 1-3-splitsingen zoals 139 x 285 ontbreken)")
hits = trials = 0
for _ in range(20000):
    m1, m2 = random.choice(sp), random.choice(sp)
    u1, v1 = ld[m1], m1 // ld[m1]; u2, v2 = ld[m2], m2 // ld[m2]; m = m1*m2
    kandidaten = [(u1*u2, v1*v2), (u1*v2, v1*u2), (u1*v1, u2*v2), (u1, v1*u2*v2), (v1, u1*u2*v2), (u2, u1*v1*v2), (v2, u1*v1*u2)]
    best = min(kandidaten, key=lambda t: abs(t[0]-t[1])); trials += 1
    hits += (min(best) == min((ld[m], m // ld[m])))
print(f"    met alle zeven paringen (3 van type 2-2, 4 van type 1-3): {hits/trials*100:.1f}% -- bewijsbaar 100% want dit zijn alle delerparen van p1q1p2q2")
# (c) optellen in spreidingsnotatie: kosten = herontbinden; meet gemiddeld aantal proefdelingen voor m1+m2
kost = 0; tr = 0
for _ in range(5000):
    m1, m2 = random.choice(sp), random.choice(sp); m = m1 + m2
    # kosten van strakste paar vinden zonder tabel: proefdeling vanaf isqrt(m) omlaag
    d = math.isqrt(m); c = 0
    while m % d: d -= 1; c += 1
    kost += c + 1; tr += 1
print(f"(c) optellen: gemiddeld {kost/tr:.1f} proefdelingen om (F,B) van m1+m2 te vinden (vermenigvuldigen: 3 vergelijkingen).")
print(f"(c) de puzzel als conversie: n -> sqrt n -> (F,B) = {[(f, (lambda m: (m, F2(m)//2, (F2(m)//2)**2 - m))(math.isqrt(n))) for n, f in RIJEN][:3]} ...")
print(f"tijd {time.time()-t0:.1f}s")
