"""Ronde 29, idee 10: asymptotische reeks van S(x) = #{m ≤ x : m = p·q, 3 ≤ p < q priem} tot vierde orde, met gesloten constanten.
Afleiding (zie 26.8, 27.9, 28.9): met L = ln x, u = ln p/L, F_k(x) = Σ_{3≤p≤√x} 1/(p(1−u)^k) en Σ_{3≤p≤y} ln^n p/p = ln^n y/n + c_n' (c_n' = c_n − ln^n2/2, p = 2 eruit):
  F_k = ln ln √x + M − ½ + I_k + Σ_{n≥1} C(n+k−1, k−1) c_n'/L^n,  I_k = ∫₀^{½}((1−u)^{−k} − 1) du/u = ln 2 + Σ_{j=1}^{k−1} (2^j − 1)/j.
  π(y) ≈ li(y) = Σ_k (k−1)! y/ln^k y  ⇒  Σ_p π(x/p) = Σ_k (k−1)! (x/L^k) F_k;   Σ_{3≤p≤√x} π(p) = π(√x)(π(√x)+1)/2 − 1 ≈ (2x/L²)(1 + 4/L + 20/L² + 128/L³).
  S(x) = Σ_{m≥1} (x/L^m) A_{m−1},  A_{m−1} = Σ_{k=1}^{m} (k−1)! [δ_{km}(ln ln x + M − ½ − ln 2 + I_k) + [m>k] C(m−1, k−1) c_{m−k}'] − B_m,  B = (0, 2, 8, 40, 256).
Constanten: M (Mertens), c₁ = E₁ = −γ − Σ ln p/(p(p−1)), c₂ = −(γ²+2γ₁) − Σ(2p−1)ln²p/(p(p−1)²), c₃ = −(3γ₂+6γγ₁+2γ³) − Σ ln³p Σ_{j≥2} j²/p^j (28.9).
Niet-machtstermen: π(y) = R(y) + osc met R(y) ≈ li(y) − ½ li(√y): Σ_p ½li(√(x/p)) ~ x^{¾}/L² (apart meegenomen); oscillatie ~ x^{¾}/ln²x (28.10).
Toets: exacte C-tellingen (24.10/26.8) tot 5·10⁹, li-model (echte priemen ≤ 10⁷) tot 10¹⁴; S(10^k) voor k = 10, 20, 30, 50, 100 met foutmarge."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
gamma = 0.5772156649015329; g1 = -0.0728158454836767; g2 = -0.0096903631928723; M = 0.2614972128476428; LN2 = math.log(2)
# priemmachtsommen (28.9)
PR7 = [p for p in priemen(10**7) if p > 2]
def pm_sums(p):
    x = 1.0/p; lp = math.log(p)
    return lp*x*x/(1-x), lp*lp*x*x*(2-x)/(1-x)**2, lp**3*((x*(1+x)/(1-x)**3) - x)
G1 = G2 = G3 = 0.0
for p in [2] + PR7[:70000]:
    a, b, c = pm_sums(p); G1 += a; G2 += b; G3 += c
c1 = -gamma - G1; c2 = -(gamma**2 + 2*g1) - G2; c3 = -(3*g2 + 6*gamma*g1 + 2*gamma**3) - G3
cp = [None, c1 - LN2/2, c2 - LN2**2/4, c3 - LN2**3/8]   # c_n' zonder p = 2
def I(k): return LN2 + sum((2**j - 1)/j for j in range(1, k))
B = [0, 0, 2, 8, 40, 256]
def A(m, LL):   # coefficient van x/L^m
    s = 0.0
    for k in range(1, m+1):
        fk = math.factorial(k-1)
        if k == m: s += fk * (LL + M - 0.5 - LN2 + I(k))
        else:
            n = m - k
            if n <= 3: s += fk * math.comb(m-1, k-1) * cp[n]
            else: return None   # c_4' niet beschikbaar
    return s - B[m]
P("# Ronde 29 idee 10: asymptotische reeks S(x) = Σ_m (x/L^m) A_{m−1}(ln ln x) tot vierde orde, gesloten constanten (M, E₁, Stieltjes, priemmachtsommen)")
P(f"# c₁' = {cp[1]:.6f}, c₂' = {cp[2]:.6f}, c₃' = {cp[3]:.6f}; I₁..I₄ = {I(1):.4f}, {I(2):.4f}, {I(3):.4f}, {I(4):.4f}; B = 2, 8, 40 (Σπ(p) = π(√x)(π(√x)+1)/2 − 1)")
P("coëfficiënten (met LL = ln ln x):")
P(f"  A₀ = LL + M − ½ = LL {M-0.5:+.6f}")
P(f"  A₁ = LL + M + ½ + c₁' − 2 = LL {M+0.5+cp[1]-2:+.6f}      (26.8/27.9: −2,917658)")
P(f"  A₂ = 2LL + 2(M − ½ − ln2 + I₃) + c₂' + 2c₁' − 8 = 2LL {2*(M-0.5-LN2+I(3)) + cp[2] + 2*cp[1] - 8:+.6f}")
P(f"  A₃ = 6LL + 6(M − ½ − ln2 + I₄) + 6c₁' + 3c₂' + c₃' − 40 = 6LL {6*(M-0.5-LN2+I(4)) + 6*cp[1] + 3*cp[2] + cp[3] - 40:+.6f}")
def li(x):
    if x < 2: return 0.0
    L = math.log(x); s = gamma + math.log(L); term = 1.0
    for k in range(1, 400):
        term *= L / k; s += term / k
        if term / k < 1e-17 * abs(s): break
    return s
def S_series(x, orde):
    L = math.log(x); LL = math.log(L); return sum(x / L**m * A(m, LL) for m in range(1, orde+1))
def S_li(x):   # li-model met echte priemen, en de −½li(√y)-correctie apart
    s = 0.0; corr = 0.0
    for p in PR7:
        if p * p > x: break
        y = x / p; s += li(y) - li(p); corr += 0.5 * li(math.sqrt(y))
    return s, corr
meting = [(1e5, 18181), (3e5, 52682), (1e6, 168330), (1e7, 1555366), (1e8, 14424896), (1e9, 134429269), (5e9, 641671468)]
P(f"\n[1] tegen exacte tellingen: verhouding S_exact / reeks per orde, li-model en li − ½li(√·)-correctie:")
P(f"  {'x':>6} {'S exact':>11} {'1e':>7} {'2e':>7} {'3e':>7} {'4e':>7} {'li':>7} {'li−½li√':>8} {'|A₃-term|/S':>11} {'½li√-term/S':>11}")
for x, Sx in meting:
    L = math.log(x); LL = math.log(L); sl, cr = S_li(x)
    r = [Sx / S_series(x, o) for o in (1, 2, 3, 4)]
    P(f"  {x:>6.0e} {Sx:>11d} {r[0]:>7.4f} {r[1]:>7.4f} {r[2]:>7.4f} {r[3]:>7.4f} {Sx/sl:>7.4f} {Sx/(sl-cr):>8.4f} {abs(x/L**4*A(4, LL))/Sx:>11.4f} {cr/Sx:>11.4f}")
P("  (de x^{¾}-term −½Σli(√(x/p)) is bij 10⁹ nog 0,2 % van S: groter dan de vierde-orde-term; de oscillatie (28.10) is ~x^{¾}/ln²x met wisselend teken)")
P(f"\n[2] li-model tot 10¹⁴ (echte priemen ≤ 10⁷): reeks / li-model per orde:")
for ex in (10, 12, 14):
    x = 10.0**ex; sl, cr = S_li(x); L = math.log(x); LL = math.log(L)
    P(f"  x = 10^{ex}: li {sl:.6e}; reeks 1e/2e/3e/4e orde: " + ' / '.join(f"{S_series(x, o)/sl:.5f}" for o in (1, 2, 3, 4)) + f"; laatste term 4e orde / S = {x/L**4*A(4, LL)/sl:+.2e}; ½li√/S = {cr/sl:.2e}")
P("  per decade is de fout van de 3e orde (S − reeks₃)·L⁴/(x·ln ln x), moet naar de 4e-orde-coëfficiënt/ln ln x convergeren:")
for x, Sx in meting[3:]:
    L = math.log(x); LL = math.log(L); P(f"    x = {x:.0e}: {(Sx - S_series(x, 3))*L**4/(x*LL):+.3f}  (A₃/LL = {A(4, LL)/LL:+.3f})")
for ex in (10, 12, 14):
    x = 10.0**ex; sl, _ = S_li(x); L = math.log(x); LL = math.log(L); P(f"    x = 10^{ex} (li): {(sl - S_series(x, 3))*L**4/(x*LL):+.3f}  (A₃/LL = {A(4, LL)/LL:+.3f})")
P(f"\n[3] S(10^k) met de reeks (4e orde); foutmarge = grootte van de laatste term (asymptotische reeks, k!-groei) + x^{{¾}}-termen; klasse-0-fracties f₀(ℓ) = (li(x/ℓ) − li(ℓ))/S:")
P(f"  {'k':>4} {'S (4e orde)':>14} {'S/(x/ln x)':>10} {'marge':>9} {'3e orde':>14} {'f₀(3)':>7} {'f₀(5)':>7} {'f₀(7)':>7} {'c(3)':>7}")
for ex in (10, 20, 30, 50, 100):
    x = 10.0**ex; L = math.log(x); LL = math.log(L); s4 = S_series(x, 4); s3 = S_series(x, 3); marge = abs(x/L**4*A(4, LL))/s4
    f = {l: (li(x/l) - li(l)) / s4 for l in (3, 5, 7)}
    P(f"  {ex:>4} {s4:>14.5e} {s4/(x/L):>10.4f} {marge:>9.1e} {s3:>14.5e} {f[3]:>7.4f} {f[5]:>7.4f} {f[7]:>7.4f} {1/(3*f[3]) - LL:>+7.4f}")
P(f"  (26.8 gaf met 2e orde S(10³⁰) ≈ 5,8119·10²⁸ en S(10¹⁰⁰) ≈ 2,2633·10⁹⁸; c(3) → M − ½ = {M-0.5:+.4f} in de limiet)")
P("\nLezing: zie r29_p10.md. Bekende theorie: Landau 1909 (hoofdterm), Mertens, Stieltjes; de volledige coëfficiënten A₁..A₃ met de exacte Σπ(p)-identiteit zijn hier opgeschreven.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r29_10.txt', 'w').write('\n'.join(out) + '\n')
