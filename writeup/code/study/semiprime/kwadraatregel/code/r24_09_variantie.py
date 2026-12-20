"""Ronde 24, idee 9: variantie uit paarcorrelatie. Oneven semipriemen op [10⁵, 3·10⁵] als bitreeks over oneven posities (n sites, dichtheid ρ);
g(2k) = #{m, m+2k beide semipriem}/((n−k)ρ²) voor k = 1 … 2500 via popcount. Voorspelling voor vensters van H gehele getallen (n_H = H/2 sites):
Var/gem = (1−ρ) + (2ρ/n_H)·Σ_{k<n_H} (n_H − k)(g(2k) − 1); vergelijking met de gemeten verhouding (disjuncte vensters, zoals 19.8); opsplitsing h ≤ 10 (uitsluiting) tegen staart.
Idem voor priemen als controle. Bekend: variantieformule uit de paarcorrelatie (Montgomery–Soundararajan voor priemen); nieuw: toepassing op semipriemen."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import zeef
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LO, HI = 100000, 300000; LIM = HI
S = [m for m, p, q in semipriemen(LIM) if LO <= m < HI]
z = zeef(HI); PRm = [p for p in range(LO | 1, HI, 2) if z[p]]
def bits(lst):
    I = 0
    for m in lst: I |= 1 << ((m - LO - 1) >> 1)
    return I
n = (HI - LO) // 2
def analyse(lst, naam):
    I = bits(lst); N = len(lst); rho = N / n
    KMAX = 2500
    g = [0.0] * (KMAX + 1)
    for k in range(1, KMAX + 1):
        c = (I & (I >> k)).bit_count(); g[k] = c / ((n - k) * rho * rho)
    ind = bytearray(HI + 1)
    for m in lst: ind[m] = 1
    P(f"\n=== {naam}: {N} op [{LO}, {HI}), ρ (per oneven positie) = {rho:.5f}")
    P(f"  g(h) voor h = 2 … 20: " + ' '.join(f"{g[k]:.3f}" for k in range(1, 11)) + f"; h = 50: {g[25]:.3f}, 100: {g[50]:.3f}, 1000: {g[500]:.3f}, 5000: {g[2500]:.3f}")
    P(f"  {'H':>6} {'gemeten var/gem':>16} {'voorspeld':>10} {'(1−ρ)':>7} {'h≤10':>8} {'10<h≤100':>9} {'h>100':>8}  n_vensters")
    for H in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000):
        cnt = []; x = LO
        while x + H <= HI:
            cnt.append(sum(ind[x:x+H])); x += H
        nv = len(cnt); mu = sum(cnt) / nv; var = sum((c - mu) ** 2 for c in cnt) / (nv - 1)
        nH = H // 2
        def part(k0, k1): return 2 * rho / nH * sum((nH - k) * (g[k] - 1) for k in range(k0, min(k1, nH)))
        a = part(1, 6); b = part(6, 51); c = part(51, nH)
        P(f"  {H:>6} {var/mu:>16.3f} {(1-rho)+a+b+c:>10.3f} {1-rho:>7.3f} {a:>+8.3f} {b:>+9.3f} {c:>+8.3f}  {nv}")
    return rho, g
rho_s, g_s = analyse(S, "oneven semipriemen p·q")
rho_p, g_p = analyse(PRm, "oneven priemen (controle)")
P("\nLezing. De identiteit Var = Σ Var + 2 Σ Cov is exact voor stationaire reeksen; de voorspelling gebruikt de op het hele interval gemeten g(h) en ρ, de meting disjuncte vensters.")
P("Bij semipriemen is (1 − ρ) ≈ 0,65 het Bernoulli-deel; de uitsluiting bij h ≤ 10 (g(2) = 0,93, g(4), g(8) < 1) en de staart h > 100 (dichtheidsdrift en zachte anticorrelatie) brengen het naar ≈ ½.")
P("Bij priemen zijn g(2) = 1,32 (tweelingen) en g(6) = 2,64 positief, maar de staart is sterk negatief (priemen zijn 'stijf': Montgomery–Soundararajan), vandaar var/gem 0,75 → 0,42.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r24_09.txt', 'w').write('\n'.join(out) + '\n')
