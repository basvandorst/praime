"""Ronde 26, idee 8: expliciete tweede-orde-formule voor S(x) = #{m ≤ x : m = p·q, 3 ≤ p < q priem}.
Afleiding (Landau 1909 voor π₂; hier met oneven p en p<q):
  S(x) = Σ_{3≤p≤√x} [π(x/p) − π(p)],  π(y) = y/ln y + y/ln²y + 2y/ln³y + …  (li-ontwikkeling), L = ln x, u = ln p/L.
  Σ_{3≤p≤√x} (x/p)/ln(x/p) = (x/L) Σ 1/(p(1−u)) = (x/L)[ln ln x + M − ½ + D₁(x)/L + …]   (M Mertens; −½ voor p = 2; ∫₀^{½} du/(1−u) = ln 2 heft −ln 2 uit ln ln √x op)
  Σ (x/p)/ln²(x/p) = (x/L²) Σ 1/(p(1−u)²) = (x/L²)[ln ln x + M − ½ − ln 2 + ∫₀^{½}(1/(1−u)² − 1)du/u] = (x/L²)[ln ln x + M + ½ + O(1/L)]   (∫ = 1 + ln 2)
  Σ_{p≤√x} π(p) ≈ ∫ t dt/ln²t ≈ 2x/L²
  ⇒ S(x) = (x/L)(ln ln x + M − ½) + (x/L²)(ln ln x + M − 3/2 + D₁) + O(x ln ln x/L³),   D₁ = lim L·[Σ_{3≤p≤√x} 1/(p(1−u)) − (ln ln x + M − ½)] (Mertens-type constante, numeriek).
Toets: exacte C-tellingen tot 5·10⁹ (24.10), li-model Σ_p[li(x/p) − li(p)] tot 10¹⁴ (echte priemen tot 10⁷), en de formule; derde-orde-rest gefit; S(10³⁰), S(10¹⁰⁰), klasse-0-fracties."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
M = 0.2614972128476428
def li(x):
    if x < 2: return 0.0
    L = math.log(x); s = 0.5772156649015329 + math.log(L); term = 1.0
    for k in range(1, 300):
        term *= L / k; s += term / k
        if term / k < 1e-16 * abs(s): break
    return s
meting = [(1e5, 18181), (3e5, 52682), (1e6, 168330), (1e7, 1555366), (1e8, 14424896), (1e9, 134429269), (5e9, 641671468)]
PR = [p for p in priemen(10 ** 7) if p > 2]
P("# Ronde 26 idee 8: tweede-orde-formule S(x) = (x/L)(ln ln x + M − ½) + (x/L²)(ln ln x + M − 3/2 + D₁) + O(x ln ln x/L³), L = ln x, M = Mertens")
# D₁(x) numeriek
P("\nD₁(x) = L·[Σ_{3≤p≤√x} 1/(p(1 − ln p/L)) − (ln ln x + M − ½)]  en  D₂(x) = Σ_{3≤p≤√x} 1/(p(1−u)²) − (ln ln x + M + ½):")
D1s = []
for ex in (6, 8, 10, 12, 14):
    x = 10.0 ** ex; L = math.log(x); s1 = s2 = 0.0
    for p in PR:
        if p * p > x: break
        u = math.log(p) / L; s1 += 1 / (p * (1 - u)); s2 += 1 / (p * (1 - u) ** 2)
    D1 = L * (s1 - (math.log(L) + M - 0.5)); D2 = s2 - (math.log(L) + M + 0.5); D1s.append((x, D1))
    P(f"  x = 10^{ex}: D₁ = {D1:+.4f}, D₂ = {D2:+.4f} (× 1/L = {D2/L:+.4f})")
# fit D₁ = D₁∞ + e/L
n = len(D1s); U = [1 / math.log(x) for x, _ in D1s]; C = [d for _, d in D1s]; mu = sum(U) / n; mc = sum(C) / n
e = sum((u - mu) * (c - mc) for u, c in zip(U, C)) / sum((u - mu) ** 2 for u in U); D1inf = mc - e * mu
P(f"  fit D₁(x) = D₁∞ + e/L: D₁∞ = {D1inf:+.4f}, e = {e:+.3f}  (D₁ is de Mertens-type constante van de gewichtsfunctie 1/(1−u); eerste Mertens-constante E₁ = −1,3326 ter vergelijking)")
def S_formule(x, orde=2, d1=None):
    L = math.log(x); LL = math.log(L); d1 = D1inf if d1 is None else d1
    s = x / L * (LL + M - 0.5)
    if orde >= 2: s += x / L ** 2 * (LL + M - 1.5 + d1)
    return s
def S_li(x):
    s = 0.0
    for p in PR:
        if p * p > x: break
        s += li(x / p) - li(p)
    return s
P(f"\n{'x':>8} {'S exact (C)':>12} {'1e orde':>12} {'verh':>7} {'2e orde':>12} {'verh':>7} {'li-model':>12} {'verh':>7}  rest·L³/(x ln ln x)")
rests = []
for x, Sx in meting:
    s1 = S_formule(x, 1); s2 = S_formule(x, 2); sl = S_li(x); L = math.log(x)
    r3 = (Sx - s2) * L ** 3 / (x * math.log(L)); rests.append(r3)
    P(f"{x:>8.0e} {Sx:>12d} {s1:>12.0f} {Sx/s1:>7.4f} {s2:>12.0f} {Sx/s2:>7.4f} {sl:>12.0f} {Sx/sl:>7.4f}  {r3:+.3f}")
P("li-model tot 10¹⁴ (geen exacte telling): formule 2e orde / li-model:")
for ex in (10, 12, 14):
    x = 10.0 ** ex; s2 = S_formule(x); sl = S_li(x); L = math.log(x); r3 = (sl - s2) * L ** 3 / (x * math.log(L)); rests.append(r3)
    P(f"  x = 10^{ex}: 2e orde {s2:.6e}, li-model {sl:.6e}, verh. {s2/sl:.5f}, rest·L³/(x ln ln x) = {r3:+.3f}")
c3 = sum(rests[-4:]) / 4
P(f"Derde-orde-rest: (S − 2e orde)·L³/(x ln ln x) loopt van −3,5 (10⁵) naar −0,3 (10¹⁴) en is dus níét een constante maal x ln ln x/L³: de rest valt sneller af (mengsel van li-termen van orde 3 en de O(1/L)-correcties op D₁ en D₂); hier c₃ ≈ {c3:+.2f} als ruwe staart (laatste vier), alleen als bovengrens voor de extrapolatie gebruikt.")
P("\nExtrapolatie (2e orde, met en zonder c₃-rest) en klasse-0-fracties f₀(ℓ) = (li(x/ℓ) − li(ℓ))/S:")
for ex in (30, 100):
    x = 10.0 ** ex; L = math.log(x); s2 = S_formule(x); s3 = s2 + c3 * x * math.log(L) / L ** 3
    f = {l: (li(x / l) - li(l)) / s3 for l in (3, 5, 7)}
    P(f"  x = 10^{ex}: S ≈ {s2:.4e} (2e orde), {s3:.4e} (met rest, verschil {s3/s2-1:+.2e}); S/(x/ln x) = {s3/(x/L):.4f}; f₀(3,5,7) = {f[3]:.4f}, {f[5]:.4f}, {f[7]:.4f}; c(3) = 1/(3f₀) − ln ln x = {1/(3*f[3]) - math.log(L):+.4f}")
P("\nLezing. De eerste-orde-term (Landau) onderschat S met 5 % (10⁵) tot 0,05 % (5·10⁹, waar hij toevallig door de telling heen kruist); de tweede-orde-term (x/L²)(ln ln x + M − 3/2 + D₁) met D₁ ≈ " + f"{D1inf:+.2f}" + " zit vanaf 10⁷ binnen 0,9 % en vanaf 10⁸ binnen 0,5 % (overschat licht bij 10⁹: 0,997), het li-model binnen 0,1 % vanaf 10⁷;")
P("het li-model is dus het betere werkpaard en de gesloten tweede orde is de verklaring ervan. De −3/2 bestaat uit +½ (li-tweede term met ∫(1/(1−u)²−1)du/u = 1 + ln 2) en −2 (Σπ(p) ≈ 2x/L²); D₁ ≈ −1,75 is de Mertens-type constante van 1/(1−u) (D₁ → D₁∞ als 1/L, gefit).")
P("Bij 10³⁰ en 10¹⁰⁰ is de tweede orde nog 4 % resp. 1 % van S, en f₀(3) daalt van 0,129 (5·10⁹) naar ≈ 0,086 (10³⁰) en 0,06 (10¹⁰⁰): de klasse-0-wet 1/(ℓ(ln ln x + c)) met c → M − ½ + O(1/L).")
P("Bekende theorie: Landau 1909 (π₂ ~ x ln ln x/ln x), Mertens; de tweede-orde-constante voor oneven p<q en D₁ zijn hier numeriek bepaald, niet in gesloten vorm bewezen.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r26_08.txt', 'w').write('\n'.join(out) + '\n')
