"""Ronde 19, idee 10: de gaten van het veld. Primitieve roosterpunten (a,b), a+b oneven, a−b ≥ 2, die geen stip zijn, gelabeld met de
kleinste priem ℓ die a−b of a+b deelt; verdeling tegen voorspelling; aandeel stippen onder primitieve punten per kolom; beeld per ℓ."""
import math, time, sys, json, zlib, struct
from collections import Counter
t0 = time.time(); sys.path.insert(0, 'code')
from r14_common import zeef
src = open('code/raster_png.py').read()
exec(src[src.index('class Img'):src.index('def kleur')])   # alleen de Img-klasse (de module tekent anders zelf beelden)
out = []
def P(*a):
    t = ' '.join(str(x) for x in a); print(t); out.append(t)
D = json.load(open('results/lijst_13861.json'))['rows']
stip = {(r[0], r[1]) for r in D}
AMAX = 500
s = zeef(2 * AMAX + 2)
spf = list(range(2 * AMAX + 2))
for p in range(2, int((2 * AMAX + 2) ** .5) + 1):
    if spf[p] == p:
        for k in range(p * p, 2 * AMAX + 2, p):
            if spf[k] == k: spf[k] = p
# 1. zijn alle stippen primitief?
P(f"1. ggd(a,b) = 1 voor alle {len(D)} stippen: {all(math.gcd(r[0], r[1]) == 1 for r in D)}; a+b oneven voor alle: {all((r[0]+r[1]) % 2 == 1 for r in D)}")
P("   (bewijs: ggd(a,b) deelt a−b = p en a+b = q, dus 1; a+b = q oneven)")
# 2. kandidaten in de driehoek a ≤ AMAX: a+b oneven, 1 ≤ b ≤ a−2, ggd = 1
kand = [(a, b) for a in range(3, AMAX + 1) for b in range(1, a - 1) if (a + b) % 2 == 1 and math.gcd(a, b) == 1]
nprim_all = sum(1 for a in range(3, AMAX + 1) for b in range(1, a - 1) if (a + b) % 2 == 1)
P(f"\n2. Roosterpunten met a ≤ {AMAX}, 1 ≤ b ≤ a−2, a+b oneven: {nprim_all}; daarvan primitief (ggd=1): {len(kand)} ({len(kand)/nprim_all:.4f}; theorie voor pariteit-oneven paren 8/π² = {8/math.pi**2:.4f})")
in_tri = sum(1 for r in D if r[0] <= AMAX)
P(f"   stippen in de driehoek: {in_tri} = {in_tri/len(kand):.4f} van de primitieve punten")
# label ℓ voor gaten
def label(a, b):
    p, q = a - b, a + b
    lp = spf[p] if p > 1 else 10**9; lq = spf[q]
    # kleinste priem die p of q deelt; als p priem én q priem → stip
    return min(lp, lq)
gat = Counter(); gaten = []
for a, b in kand:
    if (a, b) in stip: continue
    p, q = a - b, a + b
    if s[p] and s[q]: raise SystemExit(f"fout: ({a},{b}) zou stip moeten zijn")
    # label: kleinste priem ℓ die een SAMENGESTELDE van p, q deelt (de obstructie); ℓ = p zelf telt niet als obstructie
    cands = []
    if not s[p]: cands.append(spf[p])
    if not s[q]: cands.append(spf[q])
    l = min(cands); gat[l] += 1; gaten.append((a, b, l))
ngat = len(gaten)
P(f"   gaten (primitief, geen stip): {ngat}")
P("\n3. Verdeling van het obstructielabel ℓ (kleinste priem die de samengestelde van a−b, a+b deelt) tegen twee voorspellingen:")
P("   naïef (2/ℓ)∏_{ℓ′<ℓ}(1−2/ℓ′) en primitief 2/(ℓ+1)∏_{ℓ′<ℓ}(1−2/(ℓ′+1)) [bij ggd(a,b)=1 is (a,b) mod ℓ uniform over ℓ²−1 paren ≠ (0,0); a ≡ ±b geeft 2(ℓ−1) paren]")
P(f"   {'ℓ':>4s} {'gaten':>6s} {'fractie':>8s} {'naïef':>8s} {'primitief':>9s}  {'echt/prim':>9s}")
odd_primes = [p for p in range(3, 200) if s[p]]
rest_n = 1.0; rest_p = 1.0
cum_frac = 0
for l in odd_primes:
    if l > 60: break
    fn = 2 / l * rest_n; fp = 2 / (l + 1) * rest_p
    rest_n *= (1 - 2 / l); rest_p *= (1 - 2 / (l + 1))
    fr = gat[l] / len(kand)
    P(f"   {l:4d} {gat[l]:6d} {fr:8.4f} {fn:8.4f} {fp:9.4f}  {fr/fp:9.3f}")
P(f"   ℓ > 60: {sum(v for k, v in gat.items() if k > 60)} gaten ({sum(v for k, v in gat.items() if k > 60)/len(kand):.4f}); stippen-aandeel {in_tri/len(kand):.4f} = wat na alle ℓ overblijft (geen enkele obstructie)")
P("   staart: in de driehoek a ≤ 500 zijn a−b en a+b < 1000, en een samengesteld getal < 1000 heeft kleinste priemfactor ≤ 31; labels ℓ ≥ 37 zijn dus onmogelijk (eindig-gebied-artefact), en dat drukt ook 17–31. Bij ℓ = 3…13 klopt het primitieve model op 1–8 %.")
P("   afwijking echt/primitief < 1 bij kleine ℓ: de rijen a−b = ℓ (p = ℓ zelf priem) zijn geen obstructie en nemen juist 1/(ℓ+1)-achtige massa weg; de modellen zijn onafhankelijkheidsheuristieken (bekend zeeftheorie-type).")
# 4. aandeel stippen onder primitieve punten per kolomband a
P("\n4. Aandeel stippen onder de primitieve punten per kolomband a (vergelijk 1/ln²(2a) en C/ln²(2a) met C = 2·HL-twin-constante-achtig):")
P(f"   {'a-band':>10s} {'prim':>6s} {'stippen':>7s} {'aandeel':>8s} {'×ln²(2a)':>9s}")
for lo in range(0, AMAX, 50):
    hi = lo + 50
    pr = sum(1 for a, b in kand if lo < a <= hi); st = sum(1 for r in D if lo < r[0] <= hi)
    if pr: 
        am = lo + 25; P(f"   {lo+1:4d}-{hi:4d} {pr:6d} {st:7d} {st/pr:8.4f} {st/pr*math.log(2*am)**2:9.3f}")
P("   → aandeel × ln²(2a) is vanaf a > 50 bijna constant (6,3–6,7): dichtheid ≈ C/ln²(2a) met C ≈ 6,5. Naïef: beide oneven getallen priem (2/ln p)(2/ln q) ≈ 4/ln²(2a), gedeeld door de primitiviteitsfractie 8/π² geeft π²/2 = 4,93; de rest (×1,3) komt doordat p = a−b meestal veel kleiner is dan 2a (1/ln p groter) — dit is het product van de twee priemassen, geen nieuwe structuur.")
# 5. gatenveld per ℓ als beeld
KL = {3: (220, 50, 47), 5: (245, 130, 32), 7: (240, 200, 40), 11: (120, 190, 80), 13: (60, 150, 200), 17: (130, 90, 190)}
GRIJS = (190, 186, 178); ZWART = (25, 25, 25); NP = (248, 247, 244)
cel = 3; X0, X1, Y0, Y1 = 1, 220, 1, 160
W = (X1 - X0 + 1) * cel; H = (Y1 - Y0 + 1) * cel
im = Img(W, H)
def sx(x): return (x - X0) * cel
def sy(y): return (Y1 - y) * cel
gl = {(a, b): l for a, b, l in gaten}
for a in range(X0, X1 + 1):
    for b in range(Y0, min(Y1, a - 2) + 1):
        if (a + b) % 2 == 0: continue
        if math.gcd(a, b) != 1: c = NP
        elif (a, b) in stip: c = ZWART
        else: c = KL.get(gl[(a, b)], GRIJS)
        im.rect(sx(a), sy(b), sx(a) + cel, sy(b) + cel, c)
im.save('results/beelden/13_gatenveld.png')
P(f"\n5. Beeld results/beelden/13_gatenveld.png ({W}×{H}): zwart = stip, rood ℓ=3, oranje 5, geel 7, groen 11, blauw 13, paars 17, grijs ℓ ≥ 19, bijna-wit = niet-primitief (ggd>1); a ≤ 220, b ≤ 160.")
P("   De rode cellen vormen de lijnen a ≡ ±b (mod 3) minus de rijen a−b = 3; oranje de lijnen mod 5 die niet al rood zijn, enz.: het gatenveld is de zeef van Eratosthenes in twee richtingen (45° en −45°).")
# puzzelrijen
PUZ = {15: (4, 1), 21: (5, 2), 39: (8, 5), 65: (9, 4), 91: (10, 3), 115: (14, 9), 209: (15, 4)}
P("\n6. Puzzelrijen: de vier diagonale buurcellen (a±1, b±1) (die houden a+b oneven) en hun labels")
for m, (a, b) in PUZ.items():
    buren = []
    for da, db in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        x, y = a + da, b + db
        if y < 1 or y > x - 2: buren.append(f"({x},{y}):rand"); continue
        if (x, y) in stip: buren.append(f"({x},{y}):stip m={x*x-y*y}")
        elif math.gcd(x, y) != 1: buren.append(f"({x},{y}):ggd{math.gcd(x,y)}")
        else: buren.append(f"({x},{y}):ℓ={gl[(x,y)]}")
    P(f"   m = {m} ({a},{b}): " + ", ".join(buren))
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r19_10.txt', 'w').write('\n'.join(out) + '\n')
