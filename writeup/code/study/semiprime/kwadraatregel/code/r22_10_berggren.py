"""Ronde 22, idee 10: het veld in de Berggren-boom. Elke stip (a, b) is een primitief Pythagoras-drietal (m, 2ab, a²+b²) met oneven been m = a² − b².
Berggren (1934)/Barning/Hall: drie matrices; in (a, b)-vorm zijn de kinderen (2a−b, a), (2a+b, a), (a+2b, b) (Price 2008, "Fibonacci boxes"), de ouder is bepaald door a/b:
(1,2) → tak 1, (2,3) → tak 2, (3,∞) → tak 3. Hier: diepte en pad voor de 13 861 stippen, alle primitieve (a, b) met a ≤ 1000, alle primitieve drietallen met oneven been ≤ 3·10⁵,
en semipriem- tegen priem-benen. Waarneming: in (u, v) = (a−b, b) = (p, (q−p)/2) zijn de drie stappen het Euclides-algoritme (Romik 2008), dus diepte = som van wijzergetallen."""
import sys, os, math, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r19_common import veld, semipriemen
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def pad(a, b):
    """diepte en run-length-pad (lijst (tak, aantal)) van (a, b) naar de wortel (2, 1). u = a − b, v = b."""
    u, v = a - b, b; d = 0; runs = []
    while (u, v) != (1, 1):
        if u < v:                       # tak 1: a < 2b; k stappen: v -> v - k u
            k = (v - 1) // u; v -= k * u; d += k; runs.append((1, k))
        elif u > 2 * v:                 # tak 3: a > 3b; k stappen: u -> u - 2k v
            k = (u - 1) // (2 * v); u -= 2 * k * v; d += k; runs.append((3, k))
        else:                           # tak 2: 2b < a < 3b: (u, v) -> (2v − u, u − v)
            u, v = 2 * v - u, u - v; d += 1; runs.append((2, 1))
    return d, runs
def padstr(runs): return ' '.join(f"{t}^{k}" if k > 1 else str(t) for t, k in runs)
# controle: kinderen -> ouder
assert pad(2, 1) == (0, [])
for (a, b) in ((3, 2), (5, 2), (4, 1)):  # kinderen van (2,1): (2a−b,a)=(3,2), (2a+b,a)=(5,2), (a+2b,b)=(4,1)
    assert pad(a, b)[0] == 1, (a, b, pad(a, b))
V = veld()
P(f"veld: {len(V)} stippen (a, b); drietal (m, 2ab, a²+b²) primitief: controle ggd(a,b)=1 en a+b oneven voor alle stippen: {all(math.gcd(a,b)==1 and (a+b)%2==1 for a,b,*_ in V)}")
# 1. stippen
dv = [pad(a, b)[0] for a, b, *_ in V]
def kw(l, f): l = sorted(l); return l[min(len(l)-1, int(f*len(l)))]
def samenvat(naam, l):
    P(f"  {naam:42s} n={len(l):7d}  gem {sum(l)/len(l):8.2f}  mediaan {kw(l,0.5):5d}  kwartielen {kw(l,0.25)}/{kw(l,0.75)}  max {max(l)}  aandeel ≤ 5: {sum(1 for x in l if x<=5)/len(l):.3f}  ≤ 10: {sum(1 for x in l if x<=10)/len(l):.3f}")
P("\ndiepte in de Berggren-boom (aantal stappen naar (3,4,5) = (a,b) = (2,1)):")
samenvat("veldstippen (p<q priem <1000)", dv)
# 2. alle primitieve (a,b) met a <= 1000
alle = [(a, b) for a in range(2, 1001) for b in range(1, a) if (a + b) % 2 == 1 and math.gcd(a, b) == 1]
da = [pad(a, b)[0] for a, b in alle]
samenvat("alle primitieve (a,b), a ≤ 1000", da)
# per oneven been m = a²−b²: priem, semipriem, overig binnen a ≤ 1000
PRset = set(priemen(1000000))
dprime = [pad(a, b)[0] for a, b in alle if (a*a - b*b) in PRset]
dsemi = [pad(a, b)[0] for a, b in alle if (a*a - b*b) not in PRset and any((a*a-b*b) % p == 0 and ((a*a-b*b)//p) in PRset and p < (a*a-b*b)//p for p in priemen(1000) if p > 2 and p*p <= a*a-b*b)]
samenvat("  waarvan been priem (a−b = 1)", dprime)
samenvat("  waarvan been semipriem p<q", dsemi)
# 3. oneven been <= 3e5: alle primitieve drietallen via d | m, d < sqrt m, ggd(d, m/d) = 1; a = (d+m/d)/2, b = (m/d-d)/2
LIM = 300000
divs = [[] for _ in range(LIM + 1)]
for d in range(1, int(LIM ** 0.5) + 1, 2):
    for m in range(d * d + 2 * d, LIM + 1, 2 * d):   # m oneven veelvoud van d, m > d²
        divs[m].append(d)
dall = []; dsem = []; dpr = []
Ssem = set(m for m, p, q in semipriemen(LIM))
for m in range(3, LIM + 1, 2):
    for d in divs[m]:
        e = m // d
        if math.gcd(d, e) != 1: continue
        a, b = (d + e) // 2, (e - d) // 2
        dep = pad(a, b)[0]; dall.append(dep)
        if m in Ssem: dsem.append(dep)
        elif m in PRset: dpr.append(dep)
P(f"\noneven been m ≤ {LIM}: alle primitieve drietallen tegen semipriem- en priembenen")
samenvat("alle primitieve drietallen, m ≤ 3·10⁵", dall)
samenvat("  m semipriem (p<q), beide drietallen (d=1,p)", dsem)
samenvat("  m priem (één drietal, a−b=1)", dpr)
dsem_d1 = []; dsem_dp = []
for m, p, q in semipriemen(LIM):
    dsem_d1.append(pad((1 + m) // 2, (m - 1) // 2)[0]); dsem_dp.append(pad((p + q) // 2, (q - p) // 2)[0])
samenvat("  m semipriem, drietal d = 1 (a−b = 1)", dsem_d1)
samenvat("  m semipriem, drietal d = p (= de veldstip)", dsem_dp)
P("  bewijs voor a − b = 1: (u,v) = (1, b) → tak 1 met k = b − 1 stappen: diepte = b − 1 = (m − 1)/2 exact (priembenen zijn de diepste, lineair in m).")
P("  voor de veldstip (u, v) = (p, (q−p)/2) = (p, b): tak 1 is v → v mod u (Euclides-stap van b door p), tak 3 is u → u mod 2v (stap van p door q−p), tak 2 één stap:")
def cf_som(u, v):
    s = 0
    while v: s += u // v; u, v = v, u % v
    return s
D = [(pad(a, b)[0], a, b, p, q) for a, b, m, p, q, *_ in V]
for naam, f in (("Σ wijzergetallen van b/p", lambda a,b,p,q: cf_som(b, p)), ("Σ wijzergetallen van 2b/p = (q−p)/p", lambda a,b,p,q: cf_som(2*b, p)), ("Σ wijzergetallen van q/p", lambda a,b,p,q: cf_som(q, p)), ("(q/p − 1)/2 = b/p", lambda a,b,p,q: b/p)):
    diff = [d - f(a, b, p, q) for d, a, b, p, q in D]
    P(f"    diepte − {naam:38s}: gemiddeld {sum(diff)/len(diff):+8.3f}, mediaan {sorted(diff)[len(diff)//2]:+6.1f}, 90 % binnen [{sorted(diff)[int(0.05*len(diff))]:+.1f}, {sorted(diff)[int(0.95*len(diff))]:+.1f}]")
from r19_common import corr
P(f"    correlatie diepte ~ (q/p − 1)/2 over de 13 861 stippen: {corr([d for d, *_ in D], [b/p for d, a, b, p, q in D]):.4f}; eerste run (tak 1, k = ⌊(b−1)/p⌋) is gemiddeld {sum(((b-1)//p) for d,a,b,p,q in D if b>p)/sum(d for d,a,b,p,q in D if b>p):.3f} van de diepte bij b > p")
P("  dus: Σ wijzergetallen van b/p is een bovengrens (de diepte ligt er 3–28 onder, tak 2 comprimeert), b/p = (q/p − 1)/2 is alleen de eerste run (46 % van de diepte, correlatie 0,43): de diepte is een Euclides-som op (p, b) en geen eenvoudige functie van q/p.")
# puzzelrijen
P("\npuzzelrijen: drietal, diepte, pad (takken 1/2/3 van de wortel af gelezen = omgekeerd pad):")
for m, p, q in semipriemen(300):
    if m in (15, 21, 39, 65, 91, 115, 209):
        a, b = (p + q) // 2, (q - p) // 2; d, runs = pad(a, b)
        P(f"  m={m:4d} (a,b)=({a},{b}) drietal ({a*a-b*b}, {2*a*b}, {a*a+b*b}) diepte {d:2d} pad naar wortel: {padstr(runs)}")
# takverdeling: aandeel van de drie takken in de paden van stippen vs alle
def takaandeel(pairs):
    c = {1: 0, 2: 0, 3: 0}
    for a, b in pairs:
        for t, k in pad(a, b)[1]: c[t] += k
    s = sum(c.values()); return {t: c[t]/s for t in c}
ta = takaandeel([(a,b) for a,b,*_ in V]); tb = takaandeel(alle[::5])
P(f"\naandeel van de takken 1/2/3 in alle stappen: veldstippen {ta[1]:.3f}/{ta[2]:.3f}/{ta[3]:.3f}; alle primitieve a ≤ 1000 (steekproef 1/5) {tb[1]:.3f}/{tb[2]:.3f}/{tb[3]:.3f}")
P("Lezing: het veldstip-drietal (d = p) zit veel ondieper (mediaan 186 bij m ≤ 3·10⁵) dan het d = 1-drietal van hetzelfde been (mediaan 73 313 = (m−1)/2) en dan het gemiddelde primitieve drietal (843),")
P("omdat p en b = (q−p)/2 bij een semipriem van dezelfde orde zijn (korte Euclides), terwijl a − b = 1 een lineaire keten geeft; de diepte is géén nieuwe invariant maar een Euclides-som op (p, b) (Romik 2008, bekend), dus volledig bepaald door p en q.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r22_10.txt', 'w').write('\n'.join(out) + '\n')
