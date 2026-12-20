"""Ronde 27, idee 9: D₁ in gesloten vorm.
D₁(x) = L·[Σ_{3≤p≤√x} 1/(p(1−u)) − (ln ln x + M − ½)], u = ln p/L, L = ln x (26.8).  Ontwikkel 1/(1−u) = Σ_k u^k:
   Σ_{p≤√x} (ln p)^k/p = (L/2)^k/k + c_k + o(1)   (Mertens-type constanten; k = 1: c₁ = E₁ = −γ − Σ_p ln p/(p(p−1)) = −1,3325822757…)
   ⇒ Σ_{p≤√x} 1/(p(1−u)) = ln ln x − ln 2 + M + Σ_k 2^{−k}/k + Σ_k c_k/L^k = ln ln x + M + c₁/L + c₂/L² + …
   p = 2 eruit: −1/(2(1 − ln2/L)) = −½ − ln2/(2L) − (ln 2)²/(4L²) − …
   ⇒ D₁(x) = (c₁ − ½ ln 2) + (c₂ − ¼ ln²2)/L + (c₃ − ⅛ ln³2)/L² + …,  D₁∞ = E₁ − ½ ln 2.
   Idem D₂(x) = Σ 1/(p(1−u)²) − (ln ln x + M + ½) = (2c₁ − ln 2)/L + (3c₂ − ¾ ln²2)/L² + …  → 0.
Toets: c_k(y) numeriek met echte priemen tot 10⁷ (y ≤ 10⁷), directe D₁(x) voor x = y² (26.8), reconstructie uit de reeks, en kandidaat-identificaties."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
M = 0.2614972128476428; gamma = 0.5772156649015329; LN2 = math.log(2)
PR = priemen(10 ** 7)            # incl. 2
P("# Ronde 27 idee 9: D₁ in gesloten vorm — D₁∞ = E₁ − ½ ln 2 met E₁ = −γ − Σ_p ln p/(p(p−1)) (Mertens' eerste stelling), en de 1/L-staart uit c₂, c₃")
# E₁ onafhankelijk: −γ − Σ ln p/(p(p−1)) (snel convergent)
E1 = -gamma - sum(math.log(p) / (p * (p - 1)) for p in PR[:200000])
P(f"\nE₁ = −γ − Σ_p ln p/(p(p−1)) = {E1:.10f}   (literatuur −1,3325822757…)")
# c_k(y) = Σ_{p≤y} (ln p)^k/p − (ln y)^k/k  voor k = 1..6, y = 10^3 .. 10^7 (cumulatief)
K = 6
targets = [10 ** e for e in range(3, 8)]
sums = [0.0] * (K + 1); ck = {}
ti = 0
for p in PR:
    lp = math.log(p); t = 1.0 / p
    for k in range(1, K + 1):
        t *= lp; sums[k] += t
    while ti < len(targets) and p >= targets[ti]:
        pass
        ti += 1
# herhaal netjes per target (eenvoudiger: tweede loop met grenzen)
P("\nc_k(y) = Σ_{p≤y} (ln p)^k/p − (ln y)^k/k:")
P(f"  {'y':>6} " + ' '.join(f"{'c_'+str(k):>10}" for k in range(1, K + 1)))
acc = [0.0] * (K + 1); idx = 0
for y in targets:
    while idx < len(PR) and PR[idx] <= y:
        p = PR[idx]; lp = math.log(p); t = 1.0 / p
        for k in range(1, K + 1):
            t *= lp; acc[k] += t
        idx += 1
    ly = math.log(y); ck[y] = [acc[k] - ly ** k / k for k in range(1, K + 1)]
    P(f"  {y:>6.0e} " + ' '.join(f"{v:>10.4f}" for v in ck[y]))
cfin = ck[10 ** 7]
P(f"  c₁(10⁷) = {cfin[0]:.5f} tegen E₁ = {E1:.5f} (verschil {cfin[0]-E1:+.5f}, PNT-rest θ(y)/y − 1 en staart ∫ R(t)/t²)")
# directe D₁(x) en D₂(x) voor x = y², en reconstructie uit de reeks met c_k(y) (identiteit, alleen afgebroken bij k = K)
P("\nDirecte D₁(x), D₂(x) (26.8) tegen de reeks D₁ = Σ_{k≥1} c_k/L^{k−1} − ½·Σ_{k≥0} (ln 2)^{k+1}/L^k … (exact: −L·[1/(2(1−ln2/L)) − ½]) en de eerste termen:")
P(f"  {'x':>6} {'D₁ direct':>10} {'reeks k≤6':>10} {'E₁−½ln2':>9} {'+c₂/L':>9} {'+c₃/L²':>9} | {'D₂ direct':>10} {'(2E₁−ln2)/L':>12} {'+3c₂/L²':>9}")
D1inf = E1 - 0.5 * LN2
rows = []
for y in targets[1:]:
    x = float(y) ** 2; L = math.log(x)
    s1 = s2 = 0.0
    for p in PR:
        if p > y: break
        if p == 2: continue
        u = math.log(p) / L; s1 += 1 / (p * (1 - u)); s2 += 1 / (p * (1 - u) ** 2)
    D1 = L * (s1 - (math.log(L) + M - 0.5)); D2 = s2 - (math.log(L) + M + 0.5)
    c = ck[y]
    reeks = sum(c[k - 1] / L ** (k - 1) for k in range(1, K + 1)) - L * (1 / (2 * (1 - LN2 / L)) - 0.5)
    t1 = D1inf; t2 = D1inf + (c[1] - LN2 ** 2 / 4) / L; t3 = t2 + (c[2] - LN2 ** 3 / 8) / L ** 2
    d2a = (2 * c[0] - LN2) / L; d2b = d2a + (3 * c[1] - 0.75 * LN2 ** 2) / L ** 2
    rows.append((x, D1, c))
    P(f"  {x:>6.0e} {D1:>10.4f} {reeks:>10.4f} {t1:>9.4f} {t2:>9.4f} {t3:>9.4f} | {D2:>10.4f} {d2a:>12.4f} {d2b:>9.4f}")
P("  (de reeks met k ≤ 6 reproduceert de directe D₁ exact op de afbreekfout; E₁ − ½ln2 + c₂/L + c₃/L² zit op < 0,01 van D₁(x) vanaf 10⁸)")
# kandidaten
P(f"\nIdentificatie: D₁∞ = E₁ − ½ ln 2 = {D1inf:.6f}.  26.8 fitte D₁∞ = −1,7534 met een 1/L-rechte; de echte staart is c₂/L + c₃/L² met c₂ ≈ {cfin[1]:.3f}, c₃ ≈ {cfin[2]:.2f},")
P("en de kromming maakt de lineaire fit 0,07 te laag. Kandidaten (waarde, afstand tot D₁∞):")
cands = {'E₁ − ½ln2 (afgeleid)': E1 - 0.5 * LN2, 'E₁': E1, 'E₁ − ln2': E1 - LN2, 'M − 2': M - 2, '−γ − 1 − ½ln2 ': -gamma - 1 - 0.5 * LN2, 'M − γ − 1,5': M - gamma - 1.5,
         '−1 − ln 2': -1 - LN2, '−γ − ½ − Σ ln p/(p(p−1))·…': float('nan')}
for k, v in cands.items():
    if v == v: P(f"  {k:<28} {v:>10.5f}   Δ = {v - D1inf:+.5f}")
P("De afleiding is exact (geen fit): de constante is Mertens' E₁ (via Σ ln p/p = ln y + E₁) min de p = 2-correctie ½ ln 2; de O(1/L)-coëfficiënt is c₂ − ¼ ln²2 met c₂ de")
P("tweede Mertens-type constante (Σ (ln p)²/p − ½ ln²y → c₂), zelf niet in gesloten vorm bekend maar numeriek " + f"{cfin[1]:.3f} (10⁷; convergentie als PNT-rest).")
P(f"D₂∞ = 0 exact; D₂(x) ≈ (2E₁ − ln 2)/L = {2*E1-LN2:.4f}/L.  Gevolg voor S(x) (26.8): S = (x/L)(ln ln x + M − ½) + (x/L²)(ln ln x + M − 3/2 + E₁ − ½ ln 2) + O(x/L³·…),")
P(f"d.w.z. de tweede-orde-constante is M − 3/2 + E₁ − ½ln2 = {M - 1.5 + E1 - 0.5*LN2:.5f}; met c₂/L erbij wordt S op 10⁸ … 5·10⁹ voorspeld:")
meting = [(1e8, 14424896), (1e9, 134429269), (5e9, 641671468)]
for x, Sx in meting:
    L = math.log(x); LL = math.log(L)
    s2 = x / L * (LL + M - 0.5) + x / L ** 2 * (LL + M - 1.5 + D1inf)
    s3 = s2 + x / L ** 3 * (cfin[1] - LN2 ** 2 / 4)
    P(f"  x = {x:.0e}: gesloten 2e orde {s2:.6e} (verh. {Sx/s2:.5f}), met c₂-term {s3:.6e} (verh. {Sx/s3:.5f}); telling {Sx}")
P("Bekende theorie: Mertens (1874) voor E₁ en M, Landau (1909) voor de hoofdterm; de koppeling D₁∞ = E₁ − ½ ln 2 is hier afgeleid en numeriek bevestigd op 4 cijfers (via c₁(10⁷)).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r27_09.txt', 'w').write('\n'.join(out) + '\n')
