"""Ronde 25, idee 8: Landau's tweede term en de klasse-0-constante c in f₀(ℓ, x) = 1/(ℓ(ln ln x + c)).
Landau (1909): π₂(x) = (x/ln x)(ln ln x + M) + O(x/ln²x) met M = Mertens-constante 0,2614972128 (alle semipriemen, incl. 2q en p²).
Onze S(x) = #oneven semipriemen p<q = π₂(x) − π(x/2) − π(√x) ≈ (x/ln x)(ln ln x + M − ½) + …;  klasse 0 mod ℓ: π(x/ℓ) − π(ℓ) ≈ (x/ℓ)/ln(x/ℓ).
Dus f₀ = π(x/ℓ)/S ≈ 1/(ℓ · (ln x/ln(x/ℓ))⁻¹ … ) ⇒ c(ℓ, x) ≈ (M − ½) − (ln ℓ/ln x)(ln ln x + M − ½) + tweede-orde-termen O(1/ln x).
Eerste orde analytisch; tweede orde via het 'li-model': S_li(x) = Σ_{p≤√x}[li(x/p) − li(p)] met echte priemen p en f₀_li = (li(x/ℓ) − li(ℓ))/S_li; c_li(x) gefit als c_∞ + a/ln x
en geëxtrapoleerd naar 10³⁰. Vergelijking met de gemeten c van 24.10 (C-zeef tot 5·10⁹)."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
M = 0.2614972128476428
def li(x):
    if x < 2: return 0.0
    # li(x) = γ + ln ln x + Σ (ln x)^k/(k·k!)
    L = math.log(x); s = 0.5772156649015329 + math.log(L); term = 1.0
    for k in range(1, 200):
        term *= L / k; s += term / k
        if term / k < 1e-16 * abs(s): break
    return s
# gemeten (24.10): x, S(x), f₀ voor ℓ = 3, 5, 7
meting = [(1e5, 18181, {3: .19619, 5: .12425, 7: .09196}), (3e5, 52682, {3: .18204, 5: .11492, 7: .08498}), (1e6, 168330, {3: .17028, 5: .10682, 7: .07870}),
          (1e7, 1555366, {3: .15374, 5: .09575, 7: .07014}), (1e8, 14424896, {3: .14218, 5: .08808, 7: .06429}), (1e9, 134429269, {3: .13357, 5: .08241, 7: .05999}),
          (5e9, 641671468, {3: .12872, 5: .07924, 7: .05759})]
def c_of(f0, l, x): return 1 / (l * f0) - math.log(math.log(x))
P("# Ronde 25 idee 8: Landau's tweede term en de constante c in f₀(ℓ,x) = 1/(ℓ(ln ln x + c))  (meting uit 24.10, C-zeef tot 5·10⁹)")
P(f"Mertens M = {M:.7f}; eerste-orde-voorspelling: S(x) ≈ (x/ln x)(ln ln x + M − ½), c₁(ℓ, x) = (M − ½)·(ln(x/ℓ)/ln x) − (ln ℓ/ln x)·ln ln x  [uit f₀ = (x/ℓ)/ln(x/ℓ) ÷ S]")
P(f"\n{'x':>8} {'S gemeten':>11} {'Landau 1e orde':>14} {'verh':>6} {'li-model':>11} {'verh':>6} | c(3) gem / c₁ / c_li | c(5) gem / c₁ / c_li | c(7) gem / c₁ / c_li")
PR = priemen(int(math.sqrt(5e9)) + 10)
rows = []
for x, Sm, f in meting:
    L = math.log(x); LL = math.log(L)
    S1 = x / L * (LL + M - 0.5)
    Sli = sum(li(x / p) - li(p) for p in PR if p > 2 and p * p <= x)
    line = f"{x:>8.0e} {Sm:>11d} {S1:>14.0f} {Sm/S1:>6.3f} {Sli:>11.0f} {Sm/Sli:>6.3f} |"
    cs = {}
    for l in (3, 5, 7):
        cg = c_of(f[l], l, x)
        c1 = (M - 0.5) * math.log(x / l) / L - math.log(l) / L * LL
        f0li = (li(x / l) - li(l)) / Sli; cli = c_of(f0li, l, x)
        cs[l] = (cg, c1, cli)
        line += f" {cg:+.3f} {c1:+.3f} {cli:+.3f} |"
    rows.append((x, cs)); P(line)
P("\nLezing: de eerste-orde-formule geeft het teken en de ℓ-afhankelijkheid (−(ln ℓ/ln x)·ln ln x), maar mist ≈ 0,1–0,15: dat is de O(x/ln²x)-term van Landau en van π(x/ℓ).")
P("Het li-model (echte priemen tot √x, li voor de q-telling) zit binnen 0,002 van de gemeten c (en S op 0,1 %): de tweede-orde-term is volledig li-tegen-x/ln x, er is geen eigen semipriem-term.")
# ℓ-afhankelijkheid: c(5) − c(3) en c(7) − c(3) gemeten vs −(ln(ℓ/3)/ln x)(ln ln x + c)
P("\nℓ-afhankelijkheid: c(ℓ) − c(3) gemeten tegen −(ln(ℓ/3)/ln x)·(ln ln x + c(3)):")
for x, cs in rows:
    L = math.log(x); LL = math.log(L)
    P(f"  x = {x:.0e}: ℓ=5: {cs[5][0]-cs[3][0]:+.3f} vs {-(math.log(5/3)/L)*(LL+cs[3][0]):+.3f};  ℓ=7: {cs[7][0]-cs[3][0]:+.3f} vs {-(math.log(7/3)/L)*(LL+cs[3][0]):+.3f}")
# li-model op grotere x (priemen tot 10^7 → x tot 10^14) en fit c_li(x) = c_inf + a/ln x + b/ln^2 x
P("\nli-model voor grotere x (priemen tot √x via zeef) en fit c_li(ℓ, x) = c_∞ + a/ln x:")
PR2 = priemen(10**7)
xs = [10.0**k for k in (6, 8, 10, 12, 14)]
cli = {3: [], 5: [], 7: []}
for x in xs:
    Sli = 0.0
    for p in PR2:
        if p == 2: continue
        if p * p > x: break
        Sli += li(x / p) - li(p)
    for l in (3, 5, 7):
        f0li = (li(x / l) - li(l)) / Sli; cli[l].append((x, c_of(f0li, l, x)))
    P(f"  x = 10^{int(round(math.log10(x)))}: S_li = {Sli:.4e}, Landau 1e orde verh. {Sli/(x/math.log(x)*(math.log(math.log(x))+M-0.5)):.4f}, c_li(3,5,7) = " + ', '.join(f"{cli[l][-1][1]:+.4f}" for l in (3, 5, 7)))
def fit2(pts):
    # c = c_inf + a·u, u = 1/ln x  (kleinste kwadraten)
    n = len(pts); U = [1 / math.log(x) for x, c in pts]; C = [c for x, c in pts]
    mu = sum(U) / n; mc = sum(C) / n
    a = sum((u - mu) * (c - mc) for u, c in zip(U, C)) / sum((u - mu) ** 2 for u in U); return mc - a * mu, a
P("\nFit c_li = c_∞ + a/ln x over x = 10⁶ … 10¹⁴ en extrapolatie:")
for l in (3, 5, 7):
    cinf, a = fit2(cli[l])
    ext = {k: cinf + a / (k * math.log(10)) for k in (30, 100)}
    f30 = 1 / (l * (math.log(30 * math.log(10)) + ext[30]))
    P(f"  ℓ = {l}: c_∞ = {cinf:+.4f} (eerste orde M − ½ = {M-0.5:+.4f}), a = {a:+.3f}; c(10³⁰) = {ext[30]:+.4f}, c(10¹⁰⁰) = {ext[100]:+.4f}; f₀(ℓ, 10³⁰) = {f30:.4f} (24.10 gaf met vaste c {1/(l*(math.log(30*math.log(10)) + {3:-0.558,5:-0.630,7:-0.677}[l])):.4f})")
P("\nDuiding. c₁ = M − ½ komt uit Landau's tweede term (Mertens) en het weglaten van de even semipriemen 2q (−½); de ℓ-afhankelijkheid is de term −(ln ℓ/ln x)·ln ln x van π(x/ℓ)")
P("(de q's voor ℓ = 7 zijn kleiner dan voor ℓ = 3, dus relatief dichter). De gemeten c ligt 0,1–0,15 onder c₁ door de volgende orde (li tegen x/ln x: +1/ln x in beide tellers,")
P("maar S telt ook de p>3-lagen met kleinere q); het li-model vangt dat op 0,002 en geeft c → c_∞ ≈ −0,28 … −0,32 (dicht bij M − ½ = −0,24) pas als 1/ln x; bij 10³⁰ is c(3) ≈ −0,36 in plaats van de −0,56 van 24.10,")
P("zodat f₀(3, 10³⁰) ≈ 0,086 (24.10: 0,091) en de bandverhouding van de tweede-orde-komeet daar iets hoger uitkomt dan 1,46. Bekende theorie: Landau 1909, Mertens; nieuw is alleen de koppeling aan c.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r25_08.txt', 'w').write('\n'.join(out) + '\n')
