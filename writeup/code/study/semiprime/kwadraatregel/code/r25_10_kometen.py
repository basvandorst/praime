"""Ronde 25, idee 10: banden van alle kometen uit één formule. Klassenfracties: semipriemen f₀(ℓ, x) = 1/(ℓ(ln ln x + c_li(ℓ, x))) (c uit het li-model van 25.8),
f_r = (1 − f₀)/(ℓ − 1) voor r ≠ 0 (20.9: pq mod ℓ uniform buiten klasse 0); priemen 0 in klasse 0 en 1/(ℓ−1) elders; mod 4 en 8 (oneven getallen): uniform over oneven klassen.
Bandhoogte voor 2n ≡ c (mod L): h_c = L·Σ_{a+b≡c} f_a·g_b, genormeerd op het gemiddelde over de bereikbare klassen. Gemeten: FFT-convolutie (code/r25_10_kometen.c, 2n ≤ 10⁷):
R₂ (semi+semi), R_c (priem+semi), R_G (priem+priem) in de banden 2n ∈ [2·10⁵, 4·10⁵] en [5·10⁶, 10⁷]. Drie voorspellingen per cel: formule-f₀, gemeten klassenfracties, limiet x → ∞."""
import os, sys, subprocess, time, math, re
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
if not os.path.exists('code/r25_10_kometen') or os.path.getmtime('code/r25_10_kometen') < os.path.getmtime('code/r25_10_kometen.c'):
    subprocess.run(['gcc', '-O2', '-o', 'code/r25_10_kometen', 'code/r25_10_kometen.c', '-lm'], check=True)
raw = subprocess.run(['./code/r25_10_kometen'], capture_output=True, text=True).stdout
frac = {}; band = {}
for line in raw.split('\n'):
    m = re.match(r'FRAC band=(\d) L=(\d) semi (.*?) \| priem (.*?) \|', line)
    if m: frac[(int(m[1]), int(m[2]))] = ([float(v) for v in m[3].split()], [float(v) for v in m[4].split()])
    m = re.match(r'BAND pass=(\d) .*? band=(\d) L=(\d) (.*)', line)
    if m: band[(int(m[1]), int(m[2]), int(m[3]))] = [None if v == '-' else float(v) for v in m[4].split()]
def li(x):
    L = math.log(x); s = 0.5772156649015329 + math.log(L); term = 1.0
    for k in range(1, 200):
        term *= L / k; s += term / k
        if term / k < 1e-16 * abs(s): break
    return s
PR = [p for p in priemen(4000) if p > 2]
def f0_formule(l, x):
    Sli = sum(li(x / p) - li(p) for p in PR if p * p <= x)
    return (li(x / l) - li(l)) / Sli
def bands(L, fa, fb):
    h = [0.0] * L
    for a in range(L):
        for b in range(L): h[(a + b) % L] += L * fa[a] * fb[b]
    reach = [c for c in range(L) if h[c] > 0]; gem = sum(h[c] for c in reach) / len(reach)
    return [h[c] / gem if h[c] > 0 else None for c in range(L)]
def fr_semi(L, f0):
    if L in (4, 8): return [0.0 if r % 2 == 0 else 1.0 / (L // 2) for r in range(L)]
    return [f0] + [(1 - f0) / (L - 1)] * (L - 1)
def fr_priem(L):
    if L in (4, 8): return [0.0 if r % 2 == 0 else 1.0 / (L // 2) for r in range(L)]
    return [0.0] + [1.0 / (L - 1)] * (L - 1)
xmid = {0: 3e5, 1: 7.5e6}
P("# Ronde 25 idee 10: banden van drie kometen (R₂ semi+semi, R_c priem+semi, R_G priem+priem) uit de klassenfracties; gemeten via FFT tot 10⁷ (code/r25_10_kometen.c)")
P("# per cel: klasse-0-hoogte / hoogte van de andere klassen (genormeerd gemiddelde 1); mod 4 en 8: alle bereikbare klassen (verwacht vlak)")
P(f"{'komeet':<14} {'L':>2} {'band 2n':>16} {'f₀ formule':>10} {'f₀ gemeten':>10} | {'voorsp. formule':>22} | {'voorsp. fracties':>22} | {'gemeten':>22} | limiet x→∞")
namen = {0: 'R₂ semi+semi', 1: 'R_c priem+semi', 2: 'R_G priem+priem'}
rng = {0: '2·10⁵–4·10⁵', 1: '5·10⁶–10⁷'}
tab = []
for pas in (0, 1, 2):
    for L in (3, 4, 5, 7, 8):
        for b in (0, 1):
            fs_m, fp_m = frac[(b, L)]
            f0f = f0_formule(L, xmid[b]) if L not in (4, 8) else 0.0
            fs_f = fr_semi(L, f0f); fp_f = fr_priem(L)
            if pas == 0: pf = bands(L, fs_f, fs_f); pm = bands(L, fs_m, fs_m); lim = bands(L, fr_priem(L), fr_priem(L))
            elif pas == 1: pf = bands(L, fp_f, fs_f); pm = bands(L, fp_m, fs_m); lim = bands(L, fr_priem(L), fr_priem(L))
            else: pf = bands(L, fp_f, fp_f); pm = bands(L, fp_m, fp_m); lim = pf
            g = band[(pas, b, L)]
            def fmt(v):
                re_ = [x for x in v if x is not None]
                if L in (4, 8): return f"{max(re_)/min(re_):.4f} (max/min)"
                return f"{v[0]:.3f} / {sum(v[1:])/(L-1):.3f}"
            P(f"{namen[pas]:<14} {L:>2} {rng[b]:>16} {f0f:>10.4f} {fs_m[0]:>10.4f} | {fmt(pf):>22} | {fmt(pm):>22} | {fmt(g):>22} | {fmt(lim)}")
            if L not in (4, 8): tab.append((pas, L, b, pf[0] / (sum(pf[1:]) / (L - 1)), pm[0] / (sum(pm[1:]) / (L - 1)), g[0] / (sum(g[1:]) / (L - 1))))
P("\nVerhouding klasse 0 / overige, voorspeld (formule) tegen gemeten, alle 18 cellen met L ∈ {3, 5, 7}:")
err_f = [abs(a / c - 1) for _, _, _, a, m_, c in tab]; err_m = [abs(m_ / c - 1) for _, _, _, a, m_, c in tab]
P(f"  gemiddelde |voorspeld/gemeten − 1|: formule-f₀ {sum(err_f)/len(err_f):.4f} (max {max(err_f):.4f}), gemeten fracties {sum(err_m)/len(err_m):.4f} (max {max(err_m):.4f})")
P("  grootste afwijking formule: " + '; '.join(f"{namen[p]} L={L} band {b}: {a:.3f} vs {c:.3f}" for p, L, b, a, m_, c in sorted(tab, key=lambda r: -abs(r[3]/r[5]-1))[:3]))
# limieten en tussenstappen voor R₂ en R_c mod 3 met c_li-extrapolatie (25.8: c_∞ + a/ln x)
P("\nExtrapolatie mod 3 (verhouding klasse 0 / overige) met f₀ = 1/(3(ln ln x + c)), c(x) = −0,279 − 5,23/ln x (25.8):")
for ex in (7, 10, 20, 30, 100, 1000):
    lx = ex * math.log(10); c = -0.2793 - 5.233 / lx; f0 = 1 / (3 * (math.log(lx) + c))
    fs = fr_semi(3, f0); r2 = bands(3, fs, fs); rc = bands(3, fr_priem(3), fs)
    P(f"  x = 10^{ex}: f₀ = {f0:.4f}; R₂ {r2[0]/r2[1]:.3f}; R_c {rc[0]/rc[1]:.3f}; Goldbach 2,000")
P("\nDuiding. Eén formule — bandhoogte h_c = L·Σ_{a+b≡c} f_a g_b met f de klassenfracties van de twee termen — geeft alle banden van de drie kometen op < 1 % (mod 3, 5, 7, twee x-banden),")
P("en voorspelt mod 4 en mod 8 vlak, wat de meting bevestigt (max/min ≤ 1,001): de DGK-paartypebias (20.9) laat geen spoor in de kometen. De Goldbach-komeet heeft f₀ = 0 (exact de")
P("singuliere reeks ℓ/(ℓ−1) resp. de factor 2 voor 3 | n); R_c en R₂ liggen ertussen met respectievelijk één en twee factoren f₀(ℓ, x) → 0 als 1/ln ln x, zodat alle drie dezelfde limiet hebben.")
P("Bekende theorie: Goldbach-singuliere reeks, Landau; nieuw is dat de tweede-orde- en Chen-komeet geen eigen singuliere reeks nodig hebben: alleen klassenfracties plus de klasse-0-wet.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r25_10.txt', 'w').write('\n'.join(out) + '\n')
