"""Ronde 21, idee 10: nulmodel voor het veld — priemen < 1000 vervangen door Cramér-trekkingen (plain en wiel-30), 10 trekkingen, kenmerken vergelijken."""
import sys, os, math, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIMP = 1000
REAL = [p for p in priemen(LIMP) if p > 2]
def cramer(rnd, wiel, keep=7):
    S = [p for p in REAL if p <= keep]
    for n in range(keep + 2, LIMP, 2):
        if wiel:
            if n % 3 and n % 5 and rnd.random() < 3.75 / math.log(n): S.append(n)
        elif rnd.random() < 2 / math.log(n): S.append(n)
    return S
def kenmerken(Pr):
    """Veld uit 'priemen' Pr (oneven, < 1000): dict kenmerk -> waarde."""
    Pset = set(Pr); k = {}
    dots = [((p + q) // 2, (q - p) // 2, p * q) for i, p in enumerate(Pr) for q in Pr[i+1:]]
    k['priemen'] = len(Pr); k['stippen'] = len(dots)
    D = set((a, b) for a, b, m in dots)
    # kolommen a ≤ 500
    G = [0] * 501
    for a, b, m in dots:
        if a <= 500: G[a] += 1
    xs = list(range(100, 501)); gem = sum(G[a] for a in xs) / len(xs)
    k['kolom gem (100–500)'] = gem
    k['kolom sd/gem'] = (sum((G[a] - gem) ** 2 for a in xs) / len(xs)) ** 0.5 / gem
    g3 = sum(G[a] for a in xs if a % 3 == 0) / sum(1 for a in xs if a % 3 == 0); gn = sum(G[a] for a in xs if a % 3) / sum(1 for a in xs if a % 3)
    k['kolom 3|a / 3∤a'] = g3 / gn
    g5 = sum(G[a] for a in xs if a % 5 == 0) / sum(1 for a in xs if a % 5 == 0); k['kolom 5|a / rest'] = g5 / (sum(G[a] for a in xs if a % 5) / sum(1 for a in xs if a % 5))
    k['lege kolommen 10–500'] = sum(1 for a in range(10, 501) if G[a] == 0)
    # verschuivingen
    def C(da, db): return sum(1 for (a, b) in D if (a + da, b + db) in D)
    k['ruiten (1,1)+(1,−1)'] = C(1, 1) + C(1, -1)
    k['(3,−3) gat 6 in p'] = C(3, -3); k['(3,3) gat 6 in q'] = C(3, 3)
    k['(6,−6) gat 12'] = C(6, -6); k['(2,−2) gat 4'] = C(2, -2)
    k['gat6/gat2 (p-as)'] = C(3, -3) / max(1, C(1, -1))
    # oneven semipriemen ≤ 2999 uit deze 'priemen' en reeksen
    S = sorted(m for a, b, m in dots if m <= 2999)
    k['semipriemen ≤ 2999'] = len(S)
    Sset = set(S); runs = {}
    for m in S:
        if (m - 2) in Sset: continue
        L = 1
        while (m + 2 * L) in Sset: L += 1
        runs[L] = runs.get(L, 0) + 1
    k['reeksen lengte 1'] = runs.get(1, 0); k['reeksen lengte 2'] = runs.get(2, 0); k['reeksen ≥ 3'] = sum(v for L, v in runs.items() if L >= 3)
    k['langste reeks'] = max(runs) if runs else 0
    k['tweelingen (m,m+2) ≤ 2999'] = sum(1 for m in S if (m + 2) in Sset)
    # d = 0
    k['d = 0 (a = ⌈√m⌉)'] = sum(1 for a, b, m in dots if a == math.isqrt(m - 1) + 1)
    # gaten in de priemreeks
    gaps = {}
    for i in range(len(Pr) - 1):
        g = Pr[i + 1] - Pr[i]; gaps[g] = gaps.get(g, 0) + 1
    k['priemgat 2'] = gaps.get(2, 0); k['priemgat 6'] = gaps.get(6, 0); k['priemgat 4'] = gaps.get(4, 0)
    k['max priemgat'] = max(gaps)
    # mod 6: aandeel semipriemen ≡ 3 mod 6 (alleen 3·q bij echte priemen)
    k['semipriemen ≡ 3 mod 6 (aandeel)'] = sum(1 for m in S if m % 3 == 0) / max(1, len(S))
    return k
kr = kenmerken(REAL)
NS = 10
res = {False: [], True: []}
for wiel in (False, True):
    for s in range(NS):
        res[wiel].append(kenmerken(cramer(random.Random(1000 * wiel + s), wiel)))
def ms(vals):
    m = sum(vals) / len(vals); sd = (sum((v - m) ** 2 for v in vals) / (len(vals) - 1)) ** 0.5; return m, sd
P(f"echt veld: {kr['priemen']} oneven priemen < 1000, {kr['stippen']} stippen. Nulmodellen: {NS} trekkingen, 3·5·7 echt, daarboven Cramér (kans 2/ln n) resp. wiel-Cramér (coprime met 30, kans 3,75/ln n).")
P(f"\n{'kenmerk':34s} {'echt':>9s}   {'Cramér gem±sd':>20s}  {'z':>6s}   {'wiel-Cramér gem±sd':>20s}  {'z':>6s}")
af = {False: [], True: []}
for key in kr:
    line = f"{key:34s} {kr[key]:9.3f}" if isinstance(kr[key], float) else f"{key:34s} {kr[key]:9d}"
    for wiel in (False, True):
        m, sd = ms([r[key] for r in res[wiel]]); z = (kr[key] - m) / sd if sd > 0 else float('inf') if kr[key] != m else 0.0
        line += f"   {m:10.3f}±{sd:8.3f}  {z:+6.1f}"
        if abs(z) > 3: af[wiel].append(key)
    P(line)
P(f"\n|z| > 3 bij plain Cramér ({len(af[False])}): {af[False]}")
P(f"|z| > 3 bij wiel-Cramér ({len(af[True])}): {af[True]}")
P(f"door het wiel verklaard (wel bij plain, niet bij wiel): {[k for k in af[False] if k not in af[True]]}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'r21_10.txt'), 'w').write('\n'.join(out) + '\n')
