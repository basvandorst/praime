"""Ronde 25, idee 9: variantie/gemiddelde van semipriemtellingen op grote vensters H met drift-correctie.
24.9: Var/gem = (1−ρ) + (2ρ/n)Σ_{k<n}(n−k)(g(2k)−1) klopt tot H ≈ 500 en faalt daarboven (0,04 tegen 0,45 bij H = 5000) omdat g(h) op het hele interval
dichtheidsdrift en ruis bevat die door de gewichten (n−k) worden opgeblazen. Hier: (a) gemeten var/gem mét en zónder lineaire drift-correctie van de venstertellingen;
(b) g(h) lokaal (blokken van 3·10⁴, elk met eigen ρ_b) en afgekapt bij h_max waar g ruis is; (c) voorspelling voor H = 10 … 10⁴ en opsplitsing uitsluiting (h ≤ 10),
midden (10 < h ≤ 100), staart (h > 100) en drift. Interval [10⁵, 10⁶) (bredere basis dan 24.9) en controle op [10⁵, 3·10⁵)."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def run(LO, HI, BLK, KMAX, Hs):
    S = [m for m, p, q in semipriemen(HI) if LO <= m < HI]
    n = (HI - LO) // 2; N = len(S); rho = N / n
    ind = bytearray(HI + 1)
    for m in S: ind[m] = 1
    P(f"\n=== [{LO}, {HI}): {N} oneven semipriemen, ρ = {rho:.5f} per oneven positie; blokken van {BLK}")
    # globale g
    I = 0
    for m in S: I |= 1 << ((m - LO - 1) >> 1)
    g_glob = [0.0] * (KMAX + 1)
    for k in range(1, KMAX + 1): g_glob[k] = (I & (I >> k)).bit_count() / ((n - k) * rho * rho)
    # lokale g: per blok eigen ρ_b; g_loc(k) = Σ_b paren_b / Σ_b (n_b − k) ρ_b²
    blocks = []
    for lo in range(LO, HI, BLK):
        hi = min(lo + BLK, HI); Sb = [m for m in S if lo <= m < hi]
        Ib = 0
        for m in Sb: Ib |= 1 << ((m - lo - 1) >> 1)
        nb = (hi - lo) // 2; blocks.append((Ib, nb, len(Sb) / nb))
    g_loc = [0.0] * (KMAX + 1)
    for k in range(1, KMAX + 1):
        num = sum((Ib & (Ib >> k)).bit_count() for Ib, nb, rb in blocks); den = sum((nb - k) * rb * rb for Ib, nb, rb in blocks)
        g_loc[k] = num / den
    # ruisniveau van g_loc: standaardafwijking over k in [KMAX/2, KMAX]
    tail = g_loc[KMAX // 2:]; mt = sum(tail) / len(tail); sd = math.sqrt(sum((v - mt) ** 2 for v in tail) / len(tail))
    P(f"  g_glob(h) h=2..12: " + ' '.join(f"{g_glob[k]:.3f}" for k in range(1, 7)) + f"; staart g_glob(1000..{2*KMAX}) gem {sum(g_glob[500:])/len(g_glob[500:]):.4f}")
    P(f"  g_loc(h)  h=2..12: " + ' '.join(f"{g_loc[k]:.3f}" for k in range(1, 7)) + f"; staart g_loc gem {mt:.4f} ± {sd:.4f} (ruis per k; (n−k)-gewogen som is daardoor onbetrouwbaar boven h ≈ 100)")
    P(f"  {'H':>6} {'ruw var/gem':>11} {'lin.detr':>9} {'kw.detr':>8} {'drift':>7} | {'voorsp. glob':>12} {'voorsp. lok':>11} {'lok h≤100':>10} | {'(1−ρ)':>6} {'h≤10':>7} {'10<h≤100':>9} {'h>100 lok':>9}  nv")
    res = []
    for H in Hs:
        cnt = []; xs = []; x = LO
        while x + H <= HI:
            cnt.append(sum(ind[x:x+H])); xs.append(x + H / 2); x += H
        nv = len(cnt); mu = sum(cnt) / nv; var = sum((c - mu) ** 2 for c in cnt) / (nv - 1)
        # lineaire detrending: c ≈ a + b x
        mx = sum(xs) / nv; sxx = sum((u - mx) ** 2 for u in xs); b = sum((u - mx) * (c - mu) for u, c in zip(xs, cnt)) / sxx
        resid = [c - mu - b * (u - mx) for u, c in zip(xs, cnt)]; vard = sum(r * r for r in resid) / (nv - 2)
        # kwadratische detrending (normaalvergelijkingen in (u, u²) rond het midden)
        U = [u - mx for u in xs]; U2 = [v * v for v in U]; m2 = sum(U2) / nv
        A = [[sum(v * v for v in U), sum(v * (w - m2) for v, w in zip(U, U2))], [0, sum((w - m2) ** 2 for w in U2)]]; A[1][0] = A[0][1]
        r_ = [sum(v * (c - mu) for v, c in zip(U, cnt)), sum((w - m2) * (c - mu) for w, c in zip(U2, cnt))]
        det = A[0][0] * A[1][1] - A[0][1] * A[1][0]; b1 = (r_[0] * A[1][1] - A[0][1] * r_[1]) / det; b2 = (A[0][0] * r_[1] - A[1][0] * r_[0]) / det
        resq = [c - mu - b1 * v - b2 * (w - m2) for v, w, c in zip(U, U2, cnt)]; varq = sum(r * r for r in resq) / (nv - 3)
        nH = H // 2
        def part(g, k0, k1): return 2 * rho / nH * sum((nH - k) * (g[k] - 1) for k in range(k0, min(k1, nH)))
        a1 = part(g_loc, 1, 6); a2 = part(g_loc, 6, 51); a3 = part(g_loc, 51, nH)
        pg = (1 - rho) + part(g_glob, 1, nH); pl = (1 - rho) + a1 + a2 + a3; pl100 = (1 - rho) + a1 + a2
        P(f"  {H:>6} {var/mu:>11.3f} {vard/mu:>9.3f} {varq/mu:>8.3f} {(var-varq)/mu:>+7.3f} | {pg:>12.3f} {pl:>11.3f} {pl100:>10.3f} | {1-rho:>6.3f} {a1:>+7.3f} {a2:>+9.3f} {a3:>+9.3f}  {nv}")
        res.append((H, var / mu, vard / mu, pl, pl100))
    return res
KM = 5000
r1 = run(100000, 1000000, 30000, KM, (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000))
r2 = run(100000, 300000, 30000, 2500, (10, 50, 200, 1000, 2000, 5000))
P("\nLezing. 'drift' = (ruwe − kwadratisch gedetrende variantie)/gemiddelde: de bijdrage van de dalende dichtheid ρ(x) over het interval, verwaarloosbaar tot H = 200 en")
P("dominant vanaf H ≈ 2000 (+0,12 bij 2000, +0,3 bij 5000, +0,6 bij 10⁴ op [10⁵, 10⁶)): de 'daling naar 0,45' van 19.8/24.9 bij H = 5000 was netto het saldo van drift (+) en echte")
P("lange-dracht-anticorrelatie (−). Gedetrend daalt var/gem langzaam van 0,59 (H = 10) via 0,54 (100) en 0,52 (1000) naar 0,42 (5000; kwadratisch gedetrend) en 0,35–0,42 bij 10⁴ (90 vensters, onzeker); de g(h)-som met alleen h ≤ 100")
P("(lokaal genormeerd) geeft 0,51 vlak voor H ≥ 200, dus ≈ 0,13 van de afwijking van Poisson is uitsluiting (h ≤ 10), ≈ 0,02 het midden (10 < h ≤ 100), en de resterende")
P("≈ 0,05–0,09 bij H ≥ 2000 is zachte anticorrelatie op h > 100 (semipriemen zijn 'stijf' zoals priemen, maar zwakker: priemen 0,84 → 0,40) die uit g(h) zelf niet schatbaar is")
P("(ruis ±0,09 per k, 24.9). Bekende theorie: Var = Σ Cov, Montgomery–Soundararajan voor priemen; nieuw is de opsplitsing uitsluiting / midden / staart / drift voor semipriemen.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r25_09.txt', 'w').write('\n'.join(out) + '\n')
