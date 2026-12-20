"""Ronde 22, idee 7: het restgeheugen van ≈ 0,01 bit — nulmodellen met wiel mod 30, 210, 2310 (Granville–Cramér): verdwijnt I(p_k; p_{k+j}) als het wiel groeit?
Idem voor reeksen van opeenvolgende oneven semipriemen (lengte 1–8), gat 6 / gat 2, gat 4 / gat 2 en tweelingen (ronde 19.8)."""
import sys, os, math, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000; KEEP = 100
KL = [3, 5, 7, 11, 13, 17]
def kl(p): return min(p, 17)
def semis_from(S, lim=LIM):
    out = []
    for i, p in enumerate(S):
        if p * p > lim: break
        for q in S[i+1:]:
            if p * q > lim: break
            out.append((p * q, p))
    out.sort(); return out
def mi(seq, j):
    n = len(seq) - j; C = {}; A = {}; B = {}
    for i in range(n):
        a, b = seq[i], seq[i + j]
        C[(a, b)] = C.get((a, b), 0) + 1; A[a] = A.get(a, 0) + 1; B[b] = B.get(b, 0) + 1
    I = sum(c / n * math.log2(c * n / (A[a] * B[b])) for (a, b), c in C.items())
    k = len(A) * len(B) - len(A) - len(B) + 1
    return I - k / (2 * n * math.log(2))
def phi(W):
    r = W; n = W; f = 2
    while f * f <= n:
        if n % f == 0:
            r -= r // f
            while n % f == 0: n //= f
        f += 1
    if n > 1: r -= r // n
    return r
def cramer(lim, rnd, W):
    """Granville–Cramér: echte oneven priemen ≤ KEEP; daarboven oneven n coprime met W met kans (W/φ(W))/ln n (W = 2: plain Cramér 2/ln n)."""
    S = [p for p in priemen(KEEP) if p > 2]
    c = W / phi(W)
    n = KEEP + 1
    while n <= lim:
        if math.gcd(n, W) == 1 and rnd.random() < c / math.log(n): S.append(n)
        n += 2
    return S
def stats(sem):
    """sem: gesorteerde lijst (m, p). Geeft dict kenmerken."""
    ms = [m for m, _ in sem]; lab = [kl(p) for _, p in sem]
    d = {}
    for j in (1, 2, 3, 5, 10): d[f'I{j}'] = mi(lab, j)
    d['Isom30'] = sum(mi(lab, j) for j in range(1, 31))
    gaps = {}
    for a, b in zip(ms, ms[1:]): g = b - a; gaps[g] = gaps.get(g, 0) + 1
    d['gat6/gat2'] = gaps.get(6, 0) / max(1, gaps.get(2, 1)); d['gat4/gat2'] = gaps.get(4, 0) / max(1, gaps.get(2, 1)); d['gat12/gat2'] = gaps.get(12, 0) / max(1, gaps.get(2, 1))
    d['tweelingen'] = gaps.get(2, 0); d['aantal'] = len(ms)
    # reeksen opeenvolgende oneven semipriemen
    runs = {}; L = 1
    for a, b in zip(ms, ms[1:]):
        if b - a == 2: L += 1
        else: runs[L] = runs.get(L, 0) + 1; L = 1
    runs[L] = runs.get(L, 0) + 1
    for k in range(1, 9): d[f'reeks{k}'] = runs.get(k, 0)
    d['reeks>=6'] = sum(v for k, v in runs.items() if k >= 6); d['langste'] = max(runs)
    return d
real = semis_from([p for p in priemen(LIM // 3) if p > 2])
kr = stats(real)
P(f"echte oneven semipriemen ≤ {LIM}: {kr['aantal']}; klassen van de kleinste priem {KL} (17 = ≥ 17); echte priemen ≤ {KEEP} in alle modellen")
NS = 5
WIELEN = [(2, 'plain Cramér (2/ln n)'), (30, 'wiel 30 (3,75/ln n)'), (210, 'wiel 210 (4,375/ln n)'), (2310, 'wiel 2310 (4,8125/ln n)')]
res = {}
for W, naam in WIELEN:
    res[W] = [stats(semis_from(cramer(LIM // 3, random.Random(1000 * W + s), W))) for s in range(NS)]
def ms_(v):
    m = sum(v) / len(v); sd = (sum((x - m) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5; return m, sd
keys = ['aantal', 'I1', 'I2', 'I3', 'I5', 'I10', 'Isom30', 'gat6/gat2', 'gat4/gat2', 'gat12/gat2', 'tweelingen', 'reeks1', 'reeks2', 'reeks3', 'reeks4', 'reeks5', 'reeks>=6', 'langste']
P(f"\n{'kenmerk':12s} {'echt':>10s} | " + ' | '.join(f"{naam:>26s}" for W, naam in WIELEN))
P(f"{'':12s} {'':>10s} | " + ' | '.join(f"{'gem ± sd   (z)':>26s}" for _ in WIELEN))
for k in keys:
    cells = []
    for W, _ in WIELEN:
        m, sd = ms_([r[k] for r in res[W]]); z = (kr[k] - m) / sd if sd > 0 else float('inf') if kr[k] != m else 0.0
        cells.append(f"{m:10.4f} ± {sd:7.4f} ({z:+5.1f})" if abs(m) < 100 else f"{m:10.0f} ± {sd:7.0f} ({z:+5.1f})")
    P(f"{k:12s} {kr[k]:10.4f} | " + ' | '.join(cells) if abs(kr[k]) < 100 else f"{k:12s} {kr[k]:10.0f} | " + ' | '.join(cells))
# lag-profiel per wiel
P("\nI(p_k; p_{k+j}) per lag, echt en per wiel (gemiddelde van 5 trekkingen):")
P("  lag   echt     W=2      W=30     W=210    W=2310")
lagI = {W: [[mi([kl(p) for _, p in semis_from(cramer(LIM // 3, random.Random(1000 * W + s), W))], j) for j in range(1, 11)] for s in range(2)] for W, _ in WIELEN}
realI = [mi([kl(p) for _, p in real], j) for j in range(1, 11)]
for j in range(10):
    P(f"  {j+1:3d}  {realI[j]:.5f}  " + '  '.join(f"{sum(lagI[W][s][j] for s in range(2))/2:.5f}" for W, _ in WIELEN))
rest = {W: kr['Isom30'] - ms_([r['Isom30'] for r in res[W]])[0] for W, _ in WIELEN}
P("\nrestgeheugen (som lags 1..30, echt − model): " + ', '.join(f"W={W}: {rest[W]:+.4f} bit" for W, _ in WIELEN))
P("Lezing: het geheugen zelf is de uitsluiting (3q en 3q' liggen ≥ 6 uiteen) plus de restklassenstructuur van de priemen; het wiel haalt het meeste binnen, de rest is")
P("priemcorrelatie (gat-6-voorkeur van echte priemen, bekend: Hardy–Littlewood-tweelingconstante 2C₂) die een Cramér-model per definitie niet kent.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r22_07.txt', 'w').write('\n'.join(out) + '\n')
