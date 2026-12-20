"""Ronde 23, idee 10: geheugen van het veld in verschillende leesvolgordes. Veld = alle (a, b) met p = a − b < q = a + b oneven priem < 1000 (13 861 stippen).
Volgordes: m oplopend; kolom (a oplopend, b oplopend); rij (b oplopend, a oplopend); θ = q/p oplopend; p-rij (p, dan q); willekeurig.
Maat: wederzijdse informatie I(klasse(p_k); klasse(p_{k+j})) voor j = 1..5 (klassen 3, 5, 7, 11, 13, ≥17), echt tegen wiel-2310-Cramér-veld (echte priemen ≤ 100,
10 trekkingen; modelveld = paren van model-'priemen' < 1000, per (a, b) uniek). Plus lag-correlaties van de kolomtelling G(a) (Goldbach), ruw en na deling door
de Hardy–Littlewood-restklassefactor en een lokale trend."""
import sys, os, math, random, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
KL = [3, 5, 7, 11, 13, 17]
def kl(p): return p if p <= 13 else 17
def veld_van(primes):
    pts = []
    for i, p in enumerate(primes):
        for q in primes[i+1:]:
            pts.append(((p + q) // 2, (q - p) // 2, p * q, p, q))
    return pts
real = veld_van([p for p in priemen(999) if p > 2])
assert len(real) == 13861
def mi(seq, j):
    n = len(seq) - j; C = {}; A = {}; B = {}
    for i in range(n):
        a, b = seq[i], seq[i + j]; C[(a, b)] = C.get((a, b), 0) + 1; A[a] = A.get(a, 0) + 1; B[b] = B.get(b, 0) + 1
    I = sum(c / n * math.log2(c * n / (A[a] * B[b])) for (a, b), c in C.items())
    k = len(A) * len(B) - len(A) - len(B) + 1
    return I - k / (2 * n * math.log(2))
def H(seq):
    n = len(seq); A = {}
    for x in seq: A[x] = A.get(x, 0) + 1
    return -sum(c / n * math.log2(c / n) for c in A.values())
ORDERS = [('m oplopend', lambda pts: sorted(pts, key=lambda r: r[2])),
          ('kolom (a, dan b)', lambda pts: sorted(pts, key=lambda r: (r[0], r[1]))),
          ('kolom boustrofedon', lambda pts: [r for a in sorted(set(r[0] for r in pts)) for r in (sorted([r for r in pts if r[0] == a], key=lambda r: r[1])[:: (1 if a % 2 else -1)])]),
          ('rij (b, dan a)', lambda pts: sorted(pts, key=lambda r: (r[1], r[0]))),
          ('θ = q/p oplopend', lambda pts: sorted(pts, key=lambda r: r[4] / r[3])),
          ('p-rij (p, dan q)', lambda pts: sorted(pts, key=lambda r: (r[3], r[4]))),
          ('willekeurig', lambda pts: random.Random(1).sample(pts, len(pts)))]
KEEP = 100; W = 2310; cW = 2310 / 480
def cramer(rnd):
    S = [p for p in priemen(KEEP) if p > 2]; n = KEEP + 1
    while n < 1000:
        if math.gcd(n, W) == 1 and rnd.random() < cW / math.log(n): S.append(n)
        n += 2
    return S
NS = 10; models = [veld_van(cramer(random.Random(99 + s))) for s in range(NS)]
P(f"veld: {len(real)} stippen, H(klasse p) = {H([kl(r[3]) for r in real]):.4f} bit; modelvelden: {sum(len(m) for m in models)/NS:.0f} stippen gemiddeld ({NS} trekkingen)")
def msd(v):
    m = sum(v) / len(v); sd = (sum((x - m) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5; return m, sd
P(f"\n{'volgorde':22s} | " + ' | '.join(f"{'lag '+str(j)+': echt / model±sd (z)':>34s}" for j in (1, 2, 5)))
summary = {}
for naam, f in ORDERS:
    seq = [kl(r[3]) for r in f(real)]
    cells = []
    for j in (1, 2, 5):
        Ir = mi(seq, j); Im = [mi([kl(r[3]) for r in f(m)], j) for m in models]; mm, sd = msd(Im)
        cells.append(f"{Ir:8.4f} / {mm:7.4f}±{sd:6.4f} ({(Ir-mm)/sd if sd>0 else 0:+5.1f})"); summary[(naam, j)] = (Ir, mm, sd)
    P(f"{naam:22s} | " + ' | '.join(cells))
P("  (p-rij: label constant binnen de rij → I ≈ H; kolom: p = a − b daalt binnen de kolom → sterke ordening; beide zijn structuur van de leesvolgorde, niet van de priemen; het model heeft dezelfde volgorde-structuur)")
# kolomtelling G(a) en lag-correlaties
def Gcounts(pts):
    G = {}
    for r in pts: G[r[0]] = G.get(r[0], 0) + 1
    return [G.get(a, 0) for a in range(3, 501)]     # kolommen compleet voor a ≤ 500
def hlf(a):
    w = 1.0; x = a
    for l in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if x % l == 0: w *= (l - 1) / (l - 2)
    return w
def detrend(G, hl=True, win=15):
    A = list(range(3, 501)); Y = [g / (hlf(a) if hl else 1) for a, g in zip(A, G)]
    out = []
    for i in range(len(Y)):
        lo, hi = max(0, i - win), min(len(Y), i + win + 1); mu = sum(Y[lo:hi]) / (hi - lo); out.append(Y[i] / mu - 1 if mu > 0 else 0)
    return out
def acf(x, j):
    n = len(x) - j; mx = sum(x) / len(x); v = sum((t - mx) ** 2 for t in x) / len(x)
    return sum((x[i] - mx) * (x[i + j] - mx) for i in range(n)) / n / v if v > 0 else 0
Gr = Gcounts(real); Gm = [Gcounts(m) for m in models]
P(f"\nKolomtelling G(a), a = 3..500 (compleet): gemiddeld {sum(Gr)/len(Gr):.2f}, lag-correlaties ruw / na HL-factor + trend (echt; model ± sd):")
P(f"  {'lag':>4s} {'ruw echt':>9s} {'ruw model':>18s} | {'ontrend echt':>12s} {'ontrend model':>18s}")
dr = detrend(Gr); dm = [detrend(g) for g in Gm]; dr0 = detrend(Gr, hl=False); dm0 = [detrend(g, hl=False) for g in Gm]
for j in (1, 2, 3, 4, 5, 6):
    r_raw = acf(dr0, j); m_raw, s_raw = msd([acf(d, j) for d in dm0]); r_d = acf(dr, j); m_d, s_d = msd([acf(d, j) for d in dm])
    P(f"  {j:4d} {r_raw:+9.3f} {m_raw:+9.3f} ± {s_raw:5.3f} | {r_d:+12.3f} {m_d:+9.3f} ± {s_d:5.3f}")
P("  (ruw = alleen trend verwijderd: lag 3 en 6 positief door de factor 2 bij 3 | a; na deling door de HL-restklassefactor verdwijnt dat in echt én model)")
# welke volgorde heeft het meeste 'echte' geheugen: echt − model
P("\nEcht geheugen (echt − model) per volgorde, lag 1: " + '; '.join(f"{naam}: {summary[(naam,1)][0]-summary[(naam,1)][1]:+.4f} bit (z {(summary[(naam,1)][0]-summary[(naam,1)][1])/summary[(naam,1)][2] if summary[(naam,1)][2]>0 else 0:+.1f})" for naam, _ in ORDERS))
col = {}
for r in real: col.setdefault(r[0], []).append(r)
P("Puzzelrijen in kolomvolgorde (kolom a, alle stippen m = p·q in die kolom, b oplopend): " + '; '.join(f"a={a}: " + ', '.join(f"{r[2]}={r[3]}·{r[4]}" for r in sorted(col[a], key=lambda r: r[1])) for a in (4, 5, 8, 9, 10, 14, 15)))
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r23_10.txt', 'w').write('\n'.join(out) + '\n')
