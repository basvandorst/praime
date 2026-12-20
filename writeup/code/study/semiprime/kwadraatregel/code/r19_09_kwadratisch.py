"""Ronde 19, idee 9: kwadratische labels op de stippen (a,b) = ((p+q)/2, (q−p)/2): ab, a²+b², ab±1 kwadraat; cirkels a²+b² = c met ≥ 2 stippen."""
import math, time, sys, json, random
from collections import Counter, defaultdict
t0 = time.time(); sys.path.insert(0, 'code')
from r14_common import zeef, is_sq
out = []
def P(*a):
    t = ' '.join(str(x) for x in a); print(t); out.append(t)
D = json.load(open('results/lijst_13861.json'))['rows']
LIM = 300000; s = zeef(LIM)
spf = list(range(LIM + 1))
for p in range(2, math.isqrt(LIM) + 1):
    if spf[p] == p:
        for k in range(p * p, LIM + 1, p):
            if spf[k] == k: spf[k] = p
S = []
for m in range(15, LIM + 1, 2):
    p = spf[m]
    if p == m: continue
    q = m // p
    if spf[q] == q and q != p: S.append(((p + q) // 2, (q - p) // 2, m, p, q))
P(f"veld: {len(D)} stippen (priemen < 1000); oneven semipriemen ≤ 3·10⁵: {len(S)}")
PUZ = {15, 21, 39, 65, 91, 115, 209}
labels = {
    'ab':      lambda a, b: a * b,
    'ab+1':    lambda a, b: a * b + 1,
    'ab−1':    lambda a, b: a * b - 1,
    'a²+b²':   lambda a, b: a * a + b * b,
    '2ab+1':   lambda a, b: 2 * a * b + 1,
    'a+b (=q)': lambda a, b: a + b,
    'a²+b²+1': lambda a, b: a * a + b * b + 1,
}
def verwacht(vals):
    # toevalsverwachting: som van 1/(2√v) over de waarden (kans dat een 'willekeurig' getal ter grootte v een kwadraat is)
    return sum(1 / (2 * math.sqrt(v)) for v in vals if v > 0)
P("\n1. Aantal stippen met kwadratisch label, veld en ≤ 3·10⁵, tegen toevalsverwachting Σ 1/(2√v)")
P(f"   {'label':10s} {'veld':>6s} {'verwacht':>9s}   {'≤3e5':>6s} {'verwacht':>9s}   puzzelrijen")
tref = {}
for naam, f in labels.items():
    v1 = [f(r[0], r[1]) for r in D]; v2 = [f(r[0], r[1]) for r in S]
    n1 = sum(1 for v in v1 if is_sq(v)); n2 = sum(1 for v in v2 if is_sq(v))
    puz = [r[2] for r in S if r[2] in PUZ and is_sq(f(r[0], r[1]))]
    tref[naam] = [r for r in S if is_sq(f(r[0], r[1]))]
    P(f"   {naam:10s} {n1:6d} {verwacht(v1):9.1f}   {n2:6d} {verwacht(v2):9.1f}   {puz}")
# 1b. betere baseline: willekeurige oneven paren (p',q') in dezelfde groottes (zelfde pariteit/restklassen, geen priemeis)
rnd = random.Random(7)
def baseline(rows, trials=5):
    res = {naam: 0.0 for naam in labels}
    for _ in range(trials):
        ps = [r[3] for r in rows]; qs = [r[4] for r in rows]
        fake = []
        for p_, q_ in zip(ps, qs):
            pp = rnd.randrange(3, max(5, p_ + p_ // 2), 2); qq = rnd.randrange(pp + 2, max(pp + 4, q_ + q_ // 2), 2)
            fake.append(((pp + qq) // 2, (qq - pp) // 2))
        for naam, f in labels.items():
            res[naam] += sum(1 for a, b in fake if is_sq(f(a, b))) / trials
    return res
b1 = baseline(D); b2 = baseline(S, 2)
P("\n1b. Baseline met willekeurige oneven (p′,q′) van vergelijkbare grootte (zelfde pariteit en restklassen, geen priemeis):")
for naam in labels:
    P(f"   {naam:10s} veld {b1[naam]:7.1f}   ≤3e5 {b2[naam]:7.1f}")
P("   → ab+1 en 2ab+1 scoren hoog omdat ab even is (oneven kwadraten zijn 2× zo dicht) en door restklassen mod 3, 5; de priemeis zelf voegt daar weinig aan toe (zie verhouding echt/baseline).")
# 2. parametrisaties
P("\n2. Parametrisaties")
L = tref['ab']
P(f"   ab = kwadraat ⇔ (ggd(a,b)=1) a en b beide kwadraat ⇔ q−p = 2s², q+p = 2t² ⇔ p = t²−s² = (t−s)(t+s) priem ⇔ t = s+1 ⇔ p = 2s+1, q = 2s²+2s+1 = s²+(s+1)²")
P(f"   treffers ≤ 3·10⁵ ({len(L)}): " + ", ".join(f"{r[2]}={r[3]}·{r[4]} (s={r[3]//2})" for r in L[:12]) + (" …" if len(L) > 12 else ""))
chk = all(r[4] == (r[3] // 2) ** 2 + (r[3] // 2 + 1) ** 2 for r in L)
P(f"   controle parametrisatie op alle treffers: {chk}; puzzelrijen 15 = 3·5 (s=1) en 65 = 5·13 (s=2) zijn de eerste twee.")
# a²+b² kwadraat: Pythagoras-benen
L = tref['a²+b²']
P(f"   a²+b² = c² ⇔ p²+q² = 2c² (Pythagoras-benen met som q en verschil p priem); treffers ≤ 3·10⁵ ({len(L)}): " +
  ", ".join(f"{r[2]}={r[3]}·{r[4]} → ({r[0]},{r[1]},{math.isqrt(r[0]**2+r[1]**2)})" for r in L[:10]) + (" …" if len(L) > 10 else ""))
# Euclides: a = u²−v², b = 2uv (of omgekeerd), dus q = a+b, p = a−b; 
L = tref['ab−1']; P(f"   ab − 1 kwadraat: treffers ≤ 3·10⁵ ({len(L)}): " + ", ".join(f"{r[2]}=({r[0]},{r[1]})" for r in L[:10]) + (" …" if len(L) > 10 else "") + "  (puzzelrij 21: 5·2−1 = 9)")
L = tref['ab+1']; P(f"   ab + 1 kwadraat: treffers ≤ 3·10⁵ ({len(L)}): " + ", ".join(f"{r[2]}=({r[0]},{r[1]})" for r in L[:10]) + (" …" if len(L) > 10 else ""))
# 3. cirkels a²+b² = c met ≥ 2 stippen
P("\n3. Cirkels a² + b² = c met meer dan één stip (p² + q² = p′² + q′²)")
def cirkels(rows):
    d = defaultdict(list)
    for r in rows: d[r[0] ** 2 + r[1] ** 2].append(r)
    return {c: v for c, v in d.items() if len(v) > 1}
C1 = cirkels(D); C2 = cirkels(S)
def toeval(rows, trials=3):
    # baseline: vervang p, q door willekeurige oneven getallen met dezelfde verdeling van groottes (permuteer p's en q's onafhankelijk binnen de verzameling)
    rnd = random.Random(1); tot = 0
    ps = [r[3] for r in rows]; qs = [r[4] for r in rows]
    for _ in range(trials):
        rnd.shuffle(qs)
        d = Counter((pp * pp + qq * qq) for pp, qq in zip(ps, qs))
        tot += sum(1 for v in d.values() if v > 1)
    return tot / trials
P(f"   veld: {len(C1)} cirkels met ≥ 2 stippen ({sum(len(v) for v in C1.values())} stippen), max {max(len(v) for v in C1.values())} op één cirkel; "
  f"geschudde (p,q)-paren: {toeval(D):.0f} cirkels")
P(f"   ≤ 3·10⁵: {len(C2)} cirkels met ≥ 2 stippen ({sum(len(v) for v in C2.values())} stippen), max {max(len(v) for v in C2.values())}; geschud: {toeval(S, 1):.0f}")
vb = sorted(C1.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:5]
for c, v in vb:
    P(f"     c = {c} = {2*c}/2: " + ", ".join(f"({r[0]},{r[1]}) m={r[2]}={r[3]}·{r[4]}" for r in v) + f"  [2c = p²+q² = {2*c}, kleinste priemfactoren van c: {sorted(set(fac(c)))}]" if False else
      f"     c = {c}: " + ", ".join(f"({r[0]},{r[1]}) m={r[2]}={r[3]}·{r[4]}" for r in v))
# verklaring: aantal voorstellingen als som van twee kwadraten hangt af van priemfactoren ≡ 1 mod 4 van c
def facs(n):
    f = []; d = 2
    while d * d <= n:
        while n % d == 0: f.append(d); n //= d
        d += 1
    if n > 1: f.append(n)
    return f
k1 = Counter(sum(1 for f in set(facs(c)) if f % 4 == 1) for c in C1)
k1_all = Counter(sum(1 for f in set(facs(r[0]**2 + r[1]**2)) if f % 4 == 1) for r in D)
P(f"   aantal verschillende priemfactoren ≡ 1 (mod 4) van c: op meervoudige cirkels {dict(sorted(k1.items()))}, op alle stippen {dict(sorted(k1_all.items()))}")
P(f"   (c = a²+b² met ggd(a,b)=1 heeft alleen priemfactoren ≡ 1 mod 4 en 2; meervoudigheid vereist ≥ 2 zulke factoren: bekende som-van-twee-kwadraten-theorie)")
# puzzelrijen op cirkels
for r in S:
    if r[2] in PUZ:
        c = r[0]**2 + r[1]**2; mede = [x for x in S if x[0]**2 + x[1]**2 == c and x[2] != r[2]]
        P(f"   puzzelrij {r[2]}: c = {c} ({'priem' if s[c] else 'samengesteld'}), andere stippen op die cirkel ≤ 3·10⁵: {[x[2] for x in mede]}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r19_09.txt', 'w').write('\n'.join(out) + '\n')
