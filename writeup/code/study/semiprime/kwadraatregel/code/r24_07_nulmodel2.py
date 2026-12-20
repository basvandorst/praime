"""Ronde 24, idee 7: gecorrigeerd nulmodel. Wiel-Cramér-modellen met ONTDUBBELING (model-semipriemen tellen één keer; bij twee ontbindingen geldt de kleinste p als label),
plus alternatief 'echte priemen ≤ 1000, daarboven wiel-210-Cramér'. Herhaalt (A) de 26 veldkenmerken van 21.10 (priemen < 1000) en (B) tweeling-, reeks-, gat- en lag-statistiek
van 22.7/21.7 op oneven semipriemen ≤ 3·10⁵. Verwacht volgens 23.7: de meeste 'tekorten' van 22.7 verdwijnen; wat blijft is echte priemcorrelatie (2C₂-tweelingtekort, gat 6)."""
import sys, os, math, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def phi(W):
    r = W; n = W; f = 2
    while f * f <= n:
        if n % f == 0:
            r -= r // f
            while n % f == 0: n //= f
        f += 1
    if n > 1: r -= r // n
    return r
def cramer(lim, rnd, W, keep):
    """echte oneven priemen ≤ keep; daarboven oneven n coprime met W met kans (W/φ(W))/ln n."""
    S = [p for p in priemen(keep) if p > 2]; c = W / phi(W); n = keep + 2 if keep % 2 else keep + 1
    while n <= lim:
        if math.gcd(n, W) == 1 and rnd.random() < c / math.log(n): S.append(n)
        n += 2
    return S
# ---------- (A) veldkenmerken (21.10), met ontdubbeling ----------
LIMP = 1000
def kenmerken(Pr, dedup=True):
    k = {}
    dots = [((p + q) // 2, (q - p) // 2, p * q) for i, p in enumerate(Pr) for q in Pr[i+1:]]
    k['priemen'] = len(Pr); k['stippen'] = len(dots)
    D = set((a, b) for a, b, m in dots)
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
    def C(da, db): return sum(1 for (a, b) in D if (a + da, b + db) in D)
    k['ruiten (1,1)+(1,−1)'] = C(1, 1) + C(1, -1)
    k['(3,−3) gat 6 in p'] = C(3, -3); k['(3,3) gat 6 in q'] = C(3, 3)
    k['(6,−6) gat 12'] = C(6, -6); k['(2,−2) gat 4'] = C(2, -2)
    k['gat6/gat2 (p-as)'] = C(3, -3) / max(1, C(1, -1))
    Sl = [m for a, b, m in dots if m <= 2999]
    S = sorted(set(Sl)) if dedup else sorted(Sl)
    k['semipriemen ≤ 2999'] = len(S); k['dubbele producten ≤ 2999'] = len(Sl) - len(set(Sl))
    Sset = set(S); runs = {}
    for m in S:
        if (m - 2) in Sset: continue
        L = 1
        while (m + 2 * L) in Sset: L += 1
        runs[L] = runs.get(L, 0) + 1
    k['reeksen lengte 1'] = runs.get(1, 0); k['reeksen lengte 2'] = runs.get(2, 0); k['reeksen ≥ 3'] = sum(v for L, v in runs.items() if L >= 3)
    k['langste reeks'] = max(runs) if runs else 0
    k['tweelingen (m,m+2) ≤ 2999'] = sum(1 for m in S if (m + 2) in Sset)
    k['d = 0 (a = ⌈√m⌉)'] = sum(1 for a, b, m in dots if a == math.isqrt(m - 1) + 1)
    gaps = {}
    for i in range(len(Pr) - 1):
        g = Pr[i + 1] - Pr[i]; gaps[g] = gaps.get(g, 0) + 1
    k['priemgat 2'] = gaps.get(2, 0); k['priemgat 6'] = gaps.get(6, 0); k['priemgat 4'] = gaps.get(4, 0); k['max priemgat'] = max(gaps)
    k['semipriemen ≡ 3 mod 6 (aandeel)'] = sum(1 for m in S if m % 3 == 0) / max(1, len(S))
    return k
REAL = [p for p in priemen(LIMP) if p > 2]
kr = kenmerken(REAL)
NS = 10
MODELS_A = [('plain Cramér (3,5,7 echt)', 2, 7), ('wiel 30 (3,5,7 echt)', 30, 7), ('wiel 30, echt ≤ 100', 30, 100), ('wiel 210, echt ≤ 100', 210, 100)]
resA = {}
for naam, W, keep in MODELS_A:
    resA[naam] = [kenmerken(cramer(LIMP, random.Random(1000 * W + 7 * keep + s), W, keep)) for s in range(NS)]
def ms(vals):
    m = sum(vals) / len(vals); sd = (sum((v - m) ** 2 for v in vals) / max(1, len(vals) - 1)) ** 0.5; return m, sd
P(f"(A) Veld priemen < 1000: {kr['priemen']} oneven priemen, {kr['stippen']} stippen; {NS} trekkingen per model; semipriemen ≤ 2999 ONTDUBBELD (in 21.10 niet: daar telden dubbele producten van samengestelde model-'priemen' mee)")
P(f"{'kenmerk':34s} {'echt':>9s} | " + ' | '.join(f"{naam:>26s}" for naam, W, keep in MODELS_A))
afA = {naam: [] for naam, W, keep in MODELS_A}
for key in kr:
    line = f"{key:34s} {kr[key]:9.3f}" if isinstance(kr[key], float) else f"{key:34s} {kr[key]:9d}"
    for naam, W, keep in MODELS_A:
        m, sd = ms([r[key] for r in resA[naam]]); z = (kr[key] - m) / sd if sd > 0 else (float('inf') if kr[key] != m else 0.0)
        line += f" | {m:10.3f}±{sd:7.3f} {z:+5.1f}"
        if abs(z) > 3: afA[naam].append(key)
    P(line + "   (gem ± sd, z)")
for naam, W, keep in MODELS_A: P(f"|z| > 3 bij {naam} ({len(afA[naam])}): {afA[naam]}")
# ---------- (B) semipriemen ≤ 3·10^5 (22.7/21.7), ontdubbeld ----------
LIM = 300000
def kl(p): return min(p, 17)
def semis_from(S, lim=LIM):
    d = {}
    for i, p in enumerate(S):
        if p * p > lim: break
        for q in S[i+1:]:
            if p * q > lim: break
            m = p * q
            if m not in d: d[m] = p      # kleinste p als label (S oplopend)
    dup = sum(1 for i, p in enumerate(S) if p * p <= lim for q in S[i+1:] if p * q <= lim) - len(d)
    return sorted(d.items()), dup
def mi(seq, j):
    n = len(seq) - j; C = {}; A = {}; B = {}
    for i in range(n):
        a, b = seq[i], seq[i + j]
        C[(a, b)] = C.get((a, b), 0) + 1; A[a] = A.get(a, 0) + 1; B[b] = B.get(b, 0) + 1
    I = sum(c / n * math.log2(c * n / (A[a] * B[b])) for (a, b), c in C.items())
    k = len(A) * len(B) - len(A) - len(B) + 1
    return I - k / (2 * n * math.log(2))
def stats(sem):
    ms_ = [m for m, _ in sem]; lab = [kl(p) for _, p in sem]; d = {}
    for j in (1, 2, 3, 5): d[f'I{j}'] = mi(lab, j)
    d['Isom30'] = sum(mi(lab, j) for j in range(1, 31))
    gaps = {}
    for a, b in zip(ms_, ms_[1:]): g = b - a; gaps[g] = gaps.get(g, 0) + 1
    d['gat6/gat2'] = gaps.get(6, 0) / max(1, gaps.get(2, 1)); d['gat4/gat2'] = gaps.get(4, 0) / max(1, gaps.get(2, 1)); d['gat12/gat2'] = gaps.get(12, 0) / max(1, gaps.get(2, 1))
    d['tweelingen'] = gaps.get(2, 0); d['aantal'] = len(ms_)
    runs = {}; L = 1
    for a, b in zip(ms_, ms_[1:]):
        if b - a == 2: L += 1
        else: runs[L] = runs.get(L, 0) + 1; L = 1
    runs[L] = runs.get(L, 0) + 1
    for k in range(1, 6): d[f'reeks{k}'] = runs.get(k, 0)
    d['reeks>=6'] = sum(v for k, v in runs.items() if k >= 6); d['langste'] = max(runs)
    return d
real, _ = semis_from([p for p in priemen(LIM // 3) if p > 2]); kr2 = stats(real)
MODELS_B = [('wiel 30, echt ≤ 100 (22.7, nu ontdubbeld)', 30, 100), ('wiel 210, echt ≤ 100', 210, 100), ('wiel 210, echte priemen ≤ 1000', 210, 1000), ('wiel 210, echte p ≤ 547 = √LIM (alleen q model)', 210, 547)]
NS2 = 5; resB = {}; dups = {}
for naam, W, keep in MODELS_B:
    L_ = []; dd = []
    for s in range(NS2):
        sem, dup = semis_from(cramer(LIM // 3, random.Random(5000 * W + 3 * keep + s), W, keep)); L_.append(stats(sem)); dd.append(dup)
    resB[naam] = L_; dups[naam] = sum(dd) / NS2
P(f"\n(B) Oneven semipriemen ≤ {LIM}: echt {kr2['aantal']}; {NS2} trekkingen per model, ontdubbeld (dubbele producten per model gemiddeld: " + ', '.join(f"{naam.split(',')[0]}/{keep}: {dups[naam]:.0f}" for naam, W, keep in MODELS_B) + ")")
keys = ['aantal', 'I1', 'I2', 'I3', 'I5', 'Isom30', 'gat6/gat2', 'gat4/gat2', 'gat12/gat2', 'tweelingen', 'reeks1', 'reeks2', 'reeks3', 'reeks4', 'reeks5', 'reeks>=6', 'langste']
P(f"{'kenmerk':12s} {'echt':>10s} | " + ' | '.join(f"{naam[:30]:>30s}" for naam, W, keep in MODELS_B))
afB = {naam: [] for naam, W, keep in MODELS_B}
for k in keys:
    cells = []
    for naam, W, keep in MODELS_B:
        m, sd = ms([r[k] for r in resB[naam]]); z = (kr2[k] - m) / sd if sd > 0 else (float('inf') if kr2[k] != m else 0.0)
        cells.append((f"{m:10.4f}±{sd:7.4f} ({z:+5.1f})" if abs(m) < 100 else f"{m:10.0f}±{sd:7.0f} ({z:+5.1f})"))
        if abs(z) > 3: afB[naam].append(k)
    P((f"{k:12s} {kr2[k]:10.4f} | " if abs(kr2[k]) < 100 else f"{k:12s} {kr2[k]:10.0f} | ") + ' | '.join(cells))
for naam, W, keep in MODELS_B: P(f"|z| > 3 bij {naam} ({len(afB[naam])}): {afB[naam]}")
# dichtheidsgenormeerde maten: het ontdubbelde model heeft 7–13 % minder semipriemen (botsingen van samengestelde model-'priemen'), dus tweelingen/reeksen schalen mee
def norm(d):
    n = d['aantal']; E = n * n / (LIM / 2)
    return {'g(2) = tweelingen/(n²/(LIM/2))': d['tweelingen'] / E, 'reeks2/n': d['reeks2'] / n, 'reeks3/n': d['reeks3'] / n, 'reeks4/n': d['reeks4'] / n, 'reeks>=6/n': d['reeks>=6'] / n}
nr = norm(kr2)
P("\nDichtheidsgenormeerd (de modellen hebben 7–13 % minder semipriemen dan echt; tweelingen ∝ n², reeksen ∝ n^L):")
P(f"{'maat':30s} {'echt':>10s} | " + ' | '.join(f"{naam[:30]:>30s}" for naam, W, keep in MODELS_B))
for k in nr:
    cells = []
    for naam, W, keep in MODELS_B:
        vals = [norm(r)[k] for r in resB[naam]]; m, sd = ms(vals); z = (nr[k] - m) / sd if sd > 0 else 0.0
        cells.append(f"{m:10.5f}±{sd:8.5f} ({z:+5.1f})")
    P(f"{k:30s} {nr[k]:10.5f} | " + ' | '.join(cells))
P("\nLezing: 22.7 en 21.10 telden model-semipriemen met dubbele ontbinding dubbel (en lieten ze in de m-reeks als gat 0 staan), wat tweelingen, reeksen en lags drukte;")
P("ontdubbeld blijven alleen kenmerken over die van echte priemcorrelaties (Hardy–Littlewood) komen. Model 'echte priemen ≤ 1000' isoleert de q-kant: wat daar nog afwijkt zit in de grote priemen q.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r24_07.txt', 'w').write('\n'.join(out) + '\n')
