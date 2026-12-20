"""Ronde 21, idee 8: het veld van tweede orde — R(2n) = aantal schrijfwijzen 2n = m + m' met m ≤ m' oneven semipriemen (Goldbach voor semipriemen)."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r19_common import semipriemen, Img
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = [m for m, p, q in semipriemen(LIM)]
Sset = set(S)
P(f"oneven semipriemen ≤ {LIM}: {len(S)} (p < q, geen kwadraten)")
# convolutie via groot-geheel-getal-vermenigvuldiging: 20 bits per slot
BITS = 20
A = 0
for m in S: A |= 1 << (BITS * m)
t1 = time.time(); Sq = A * A; t_conv = time.time() - t1
mask = (1 << BITS) - 1
R = [0] * (LIM + 1)          # geordende paren (m, m') met m + m' = 2n
for n2 in range(30, LIM + 1, 2):
    R[n2] = (Sq >> (BITS * n2)) & mask
# ongeordend, m ≤ m': (geordend + [n2/2 semipriem]) / 2
Ru = [0] * (LIM + 1)
for n2 in range(30, LIM + 1, 2):
    d = 1 if (n2 // 2) in Sset else 0
    Ru[n2] = (R[n2] + d) // 2
P(f"convolutie (bigint-kwadraat, {BITS} bits/slot): {t_conv:.2f} s")
# uitzonderingen
zonder = [n2 for n2 in range(2, LIM + 1, 2) if Ru[n2] == 0]
P(f"even getallen ≤ {LIM} zonder schrijfwijze m + m' (m ≤ m'): {len(zonder)}; grootste {zonder[-1] if zonder else None}")
P(f"  alle uitzonderingen > 28: {[z for z in zonder if z > 28]}")
zonder_strict = [n2 for n2 in range(2, LIM + 1, 2) if (R[n2] - (1 if (n2//2) in Sset else 0)) == 0]
P(f"zonder schrijfwijze met m < m' strikt: {len(zonder_strict)}; grootste {zonder_strict[-1]}; uitzonderingen > 100: {[z for z in zonder_strict if z > 100]}")
# komeet: R(2n) tegen heuristiek. dichtheid oneven semipriemen rond x: ρ(x) = (aantal in [x·0.9, x·1.1]) / (0.2x) gemeten; heuristiek H(2n) = n·ρ(n)²·… 
# gebruik eenvoudige vorm: ρ(x) ≈ ln ln x / ln x (bekend, Landau) genormaliseerd op de telling
cnt = 0; cum = [0] * (LIM + 1)
for m in S: cum[m] = 1
for i in range(1, LIM + 1): cum[i] += cum[i - 1]
def rho(x):   # empirische dichtheid per geheel getal rond x (venster ±10 %)
    lo, hi = int(0.9 * x), min(LIM, int(1.1 * x))
    return (cum[hi] - cum[lo]) / (hi - lo)
P("\nkomeet: gemiddelde R(2n) per band van 2n, tegen heuristiek H = Σ_m ρ(m)ρ(2n−m)/2 ≈ n·ρ(n)²  (ρ = empirische semipriemdichtheid), per restklasse 2n mod 3 en mod 5")
P("  2n-band          gem R    H=n·ρ(n)²   R/H    | R/H voor 2n≡0,1,2 (mod 3) | 2n≡0 (mod 5) | gem R priem-Goldbach-analoog G(2n)")
pr = set(priemen(LIM))
def G(n2):
    c = 0
    for p in range(3, n2 // 2 + 1, 2):
        if p in pr and (n2 - p) in pr: c += 1
    return c
bands = [(1000, 2000), (5000, 6000), (20000, 22000), (50000, 55000), (100000, 110000), (200000, 220000), (280000, 300000)]
ratios3 = {0: [], 1: [], 2: []}
for lo, hi in bands:
    xs = list(range(lo + (lo % 2), hi, 2))
    gem = sum(Ru[x] for x in xs) / len(xs)
    H = (lo + hi) / 4 * rho((lo + hi) / 4) ** 2 * 2    # n·ρ(n)²·2: ordening m ≤ m' halveert, maar pariteit (alleen oneven m) verdubbelt ρ per oneven getal: ρ_oneven = 2ρ → n/2 · (2ρ)² /2 = n ρ²·... zie tekst
    H = ((lo + hi) / 4) * (2 * rho((lo + hi) / 4)) ** 2 / 2   # aantal oneven m ≤ n: n/2; kans beide semipriem (2ρ)²; → (n/2)(2ρ)² = 2nρ²
    r3 = {k: sum(Ru[x] for x in xs if x % 3 == k) / max(1, sum(1 for x in xs if x % 3 == k)) / H for k in (0, 1, 2)}
    for k in (0, 1, 2): ratios3[k].append(r3[k])
    r5 = sum(Ru[x] for x in xs if x % 5 == 0) / max(1, sum(1 for x in xs if x % 5 == 0)) / H
    gG = sum(G(x) for x in xs[:: max(1, len(xs) // 25)]) / len(xs[:: max(1, len(xs) // 25)]) if hi <= 60000 else float('nan')
    P(f"  {lo:6d}–{hi:6d}   {gem:8.1f}   {H:8.1f}   {gem/H:.3f}  |  {r3[0]:.3f}  {r3[1]:.3f}  {r3[2]:.3f}  |  {r5:.3f}  |  {gG:.1f}")
P(f"  banden mod 3: verhouding R(2n≡0)/R(2n≢0) gemiddeld {sum(ratios3[0])/len(bands) / (0.5*(sum(ratios3[1])+sum(ratios3[2]))/len(bands)):.3f} (priem-Goldbach: 2 voor 3 | n; ronde 18.2)")
# spreiding rond de trend: relatieve standaardafwijking per band, echt vs. Poisson
P("\nspreiding van R(2n) binnen een band (relatief), echt tegen Poisson √R/R:")
for lo, hi in bands[2:]:
    xs = list(range(lo + (lo % 2), hi, 2)); vals = [Ru[x] for x in xs]; gem = sum(vals) / len(vals)
    sd = (sum((v - gem) ** 2 for v in vals) / len(vals)) ** 0.5
    v3 = {k: [Ru[x] for x in xs if x % 3 == k] for k in (0, 1, 2)}
    sd_in = sum(((sum((v - sum(l)/len(l))**2 for v in l) / len(l)) ** 0.5) for l in v3.values()) / 3
    P(f"  {lo:6d}–{hi:6d}: gem {gem:.1f}, sd {sd:.1f} ({sd/gem:.3f}), Poisson {gem**0.5/gem:.3f}, sd binnen restklasse mod 3 {sd_in:.1f} ({sd_in/gem:.3f})")
# restklasse-mechanisme: aandeel semipriemen per klasse mod 3
c3 = {0: 0, 1: 0, 2: 0}
for m in S: c3[m % 3] += 1
P(f"\nsemipriemen per restklasse mod 3: {c3} → 2n ≡ 0 kan (1,2) en (0,0); 2n ≡ 1: (2,2),(0,1); 2n ≡ 2: (1,1),(0,2)")
f = {k: c3[k] / len(S) for k in c3}
P(f"  verwachte relatieve kolomhoogte uit de klassenfracties: 2n≡0: {2*f[1]*f[2]+f[0]**2:.3f}, 2n≡1: {f[2]**2+2*f[0]*f[1]:.3f}, 2n≡2: {f[1]**2+2*f[0]*f[2]:.3f} (×3 → {3*(2*f[1]*f[2]+f[0]**2):.3f}, {3*(f[2]**2+2*f[0]*f[1]):.3f}, {3*(f[1]**2+2*f[0]*f[2]):.3f})")
# puzzelrijen als sommen
RIJ = [15, 21, 39, 65, 91, 115, 209]
P("\npuzzelrijen: aantal schrijfwijzen van 2·m als som van twee semipriemen, en van m+m' voor paren van rijen:")
for m in RIJ: P(f"  2·{m} = {2*m}: R = {Ru[2*m]} (waaronder {m}+{m})")
P("  sommen van twee puzzelrijen die zelf semipriem zijn:", [(a, b, a + b) for i, a in enumerate(RIJ) for b in RIJ[i:] if (a + b) in Sset])
# beeld
W, H_ = 900, 420; img = Img(W, H_)
xs = list(range(30, LIM + 1, 2)); mx = max(Ru[x] for x in xs)
for x in xs[::1]:
    px = int((x / LIM) * (W - 1)); py = H_ - 1 - int(Ru[x] / mx * (H_ - 1))
    c = (200, 40, 40) if x % 3 == 0 else ((40, 90, 200) if x % 3 == 1 else (40, 160, 80))
    img.put(px, py, c)
img.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'beelden', '15_tweedeorde_komeet.png'))
P(f"\nbeeld results/beelden/15_tweedeorde_komeet.png: x = 2n tot {LIM}, y = R(2n) (max {mx}), rood 3 | 2n, blauw 2n ≡ 1, groen 2n ≡ 2 (mod 3)")
P(f"rekentijd {time.time()-t0:.1f} s")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'r21_08.txt'), 'w').write('\n'.join(out) + '\n')
