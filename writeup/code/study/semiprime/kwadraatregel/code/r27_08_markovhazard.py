"""Ronde 27, idee 8: Markov-hazard mod 30 voor de gatverdeling van oneven semipriemen (analyse van results/r27_08_raw.txt, [10⁸, 6·10⁸)).
Modellen voor P(gat ≥ g):  geometrisch (1−ρ)^{g/2−1};  A = ∏_j (1 − ρ·g(2j)) met de onvoorwaardelijke paarcorrelatie (26.7);
B = Σ_r (N_r/N) ∏_j (1 − h_r(j)) met klasse-afhankelijke hazards h_r(j) = P(m+2j semipriem | m semipriem ≡ r mod 30) (onafhankelijke posities);
Markov-renewal op klassen reproduceert de gatverdeling per definitie — getoetst via de lag-1-correlatie van opeenvolgende gaten, totaal en binnen klasse."""
import math, os, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
N = {}; H = {}; PR = {}; GG = {}
for line in open('results/r27_08_raw.txt'):
    f = line.split()
    if f[0] == 'LO': LO, X, tz = int(f[1]), int(f[3]), float(f[5])
    elif f[0] == 'N': N[int(f[1])] = int(f[2])
    elif f[0] == 'HIST': H[int(f[1])] = [int(v) for v in f[2:]]
    elif f[0] == 'PAIRS': PR[int(f[1])] = [int(v) for v in f[2:]]
    elif f[0] == 'GG': GG[int(f[1])] = [float(v) for v in f[2:]]
R = sorted(r for r in N if N[r] > 0); Ntot = sum(N.values()); nodd = (X - LO) // 2; rho = Ntot / nodd
GMAX = len(H[R[0]]) - 1; KMAX = len(PR[R[0]])
P(f"# Ronde 27 idee 8: Markov-hazard mod 30 op [{LO:.0e}, {X:.0e}): {Ntot} oneven semipriemen, ρ = {rho:.5f} per oneven positie, zeef {tz:.1f} s (code/r27_08_markovhazard.c)")
# klassen die leeg moeten zijn: m ≡ 0 mod 3 of 5 → alleen 3q / 5q: niet leeg maar dun
P("\n[1] per restklasse r (mod 30): aandeel, gemiddeld gat, P(gat = 2), P(gat ≥ 40), hazard h_r(1) = P(m+2 semipriem | m ≡ r):")
P(f"  {'r':>3} {'aandeel':>8} {'gem gat':>8} {'P(g=2)':>7} {'P(g≥40)':>9} {'h_r(1)':>7} {'h_r(2)':>7} {'h_r(3)':>7}  aard")
def aard(r):
    s = []
    if r % 3 == 0: s.append('3|m: m = 3q')
    if r % 5 == 0: s.append('5|m: m = 5q')
    if (r + 2) % 3 == 0: s.append('m+2 ≡ 0 (3)')
    if (r + 2) % 5 == 0: s.append('m+2 ≡ 0 (5)')
    return ', '.join(s) if s else 'generiek'
for r in R:
    h = H[r]; tot = sum(h); mg = sum(2 * b * h[b - 1] for b in range(1, GMAX + 1)) / tot; p2 = h[0] / tot; p40 = sum(h[19:]) / tot
    P(f"  {r:>3} {N[r]/Ntot:>8.4f} {mg:>8.3f} {p2:>7.3f} {p40:>9.2e} {PR[r][0]/N[r]:>7.3f} {PR[r][1]/N[r]:>7.3f} {PR[r][2]/N[r]:>7.3f}  {aard(r)}")
# onvoorwaardelijke paarcorrelatie g(2j)
g = [sum(PR[r][j] for r in R) / (Ntot * rho) for j in range(KMAX)]
P(f"\n[2] onvoorwaardelijke paarcorrelatie g(h), h = 2..20: " + ' '.join(f"{v:.3f}" for v in g[:10]) + f"; g(6)/g(2) = {g[2]/g[0]:.3f}; staart h = 100..120: {sum(g[49:60])/11:.4f}")
# modellen
def P_meas(gmin):   # P(gat ≥ gmin) totaal, gmin even
    b0 = gmin // 2; return sum(sum(h[b0 - 1:]) for h in H.values()) / sum(sum(h) for h in H.values())
def P_meas_r(r, gmin):
    h = H[r]; return sum(h[gmin // 2 - 1:]) / sum(h)
def P_geom(gmin): return (1 - rho) ** (gmin // 2 - 1)
def P_A(gmin):
    p = 1.0
    for j in range(1, gmin // 2):
        gj = g[j - 1] if j <= KMAX else 1.0
        p *= (1 - rho * gj)
    return p
def P_B_r(r, gmin):
    p = 1.0
    for j in range(1, gmin // 2):
        hj = PR[r][j - 1] / N[r] if j <= KMAX else rho
        p *= (1 - hj)
    return p
def P_B(gmin): return sum(N[r] * P_B_r(r, gmin) for r in R) / Ntot
P(f"\n[3] staart P(gat ≥ g): gemeten / geometrisch / model A (onvoorwaardelijke hazard) / model B (klasse-hazard mod 30):")
P(f"  {'g':>4} {'gemeten':>10} {'geom':>10} {'verh':>6} {'A':>10} {'verh':>6} {'B':>10} {'verh':>6}")
for gm in (4, 6, 8, 10, 12, 16, 20, 26, 30, 40, 50, 60, 70, 80, 90, 100):
    pm = P_meas(gm); pg = P_geom(gm); pa = P_A(gm); pb = P_B(gm)
    P(f"  {gm:>4} {pm:>10.3e} {pg:>10.3e} {pm/pg:>6.3f} {pa:>10.3e} {pm/pa:>6.3f} {pb:>10.3e} {pm/pb:>6.3f}")
def slope(fn, gs):
    xs = [gm for gm in gs if fn(gm) > 0]; ys = [math.log(fn(gm)) for gm in xs]; n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    return -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
gs = range(40, 101, 2)
lm, lg_, la, lb = slope(P_meas, gs), slope(P_geom, gs), slope(P_A, gs), slope(P_B, gs)
P(f"\n  staarthelling λ (g = 40..100, per eenheid g): gemeten {lm:.5f}, geometrisch ρ/2 = {lg_:.5f} (verh. {lm/lg_:.3f}), model A {la:.5f} (verh. {lm/la:.3f}), model B {lb:.5f} (verh. {lm/lb:.3f})")
P(f"  aandeel van de extra steilheid (λ_gemeten − λ_geom) dat model A verklaart: {(la-lg_)/(lm-lg_):.2f}; model B: {(lb-lg_)/(lm-lg_):.2f}")
P("\n[4] per klasse: staarthelling gemeten tegen model B (zelfde klasse), g = 40..100:")
P(f"  {'r':>3} {'λ gemeten':>10} {'λ B':>9} {'verh':>6} {'P(≥40) gem':>11} {'B':>10}")
for r in R:
    lr = slope(lambda gm, r=r: P_meas_r(r, gm), gs); lbr = slope(lambda gm, r=r: P_B_r(r, gm), gs)
    P(f"  {r:>3} {lr:>10.5f} {lbr:>9.5f} {lr/lbr:>6.3f} {P_meas_r(r, 40):>11.3e} {P_B_r(r, 40):>10.3e}")
# gat-gat-correlatie: totaal en binnen klasse (middelste punt)
n_all = sum(GG[r][0] for r in R)
S1 = sum(GG[r][1] for r in R); S2 = sum(GG[r][2] for r in R); S12 = sum(GG[r][3] for r in R); Q1 = sum(GG[r][4] for r in R); Q2 = sum(GG[r][5] for r in R)
m1, m2 = S1 / n_all, S2 / n_all
cov_tot = S12 / n_all - m1 * m2; v1 = Q1 / n_all - m1 ** 2; v2 = Q2 / n_all - m2 ** 2
r_tot = cov_tot / math.sqrt(v1 * v2)
cov_in = 0.0; v1_in = 0.0; v2_in = 0.0
for r in R:
    n, s1, s2, s12, q1, q2 = GG[r]
    cov_in += s12 - s1 * s2 / n; v1_in += q1 - s1 ** 2 / n; v2_in += q2 - s2 ** 2 / n
cov_in /= n_all; v1_in /= n_all; v2_in /= n_all
r_in = cov_in / math.sqrt(v1_in * v2_in)
P(f"\n[5] lag-1-correlatie van opeenvolgende gaten (g_k, g_{{k+1}}), {n_all} paren: totaal r = {r_tot:+.5f} (cov {cov_tot:+.4f}); binnen de klasse van het middelste punt r = {r_in:+.5f} (cov {cov_in:+.4f});")
P(f"  door de klasse verklaard deel van de covariantie: {1 - cov_in/cov_tot if cov_tot else float('nan'):.2f}; variantie van het gat totaal {v1:.3f}, binnen klasse {v1_in:.3f}")
P("  per klasse van het middelste punt: gem g_vorig, gem g_volgend, cov binnen klasse:")
for r in R:
    n, s1, s2, s12, q1, q2 = GG[r]
    c = s12 / n - (s1 / n) * (s2 / n); P(f"    r = {r:>2}: {s1/n:>6.3f} {s2/n:>6.3f} cov {c:+.4f} corr {c/math.sqrt((q1/n-(s1/n)**2)*(q2/n-(s2/n)**2)):+.4f}")
P("\nLezing: zie r27_p08.md. Bekende theorie: Gallagher (Poisson-gaten voor priemen), Cramér; de klasse-hazard is een eigen constructie. Eén bereik [10⁸, 6·10⁸), g ≤ 100 (staartbins boven 200 samengevoegd).")
P(f"\nrekentijd analyse {time.time()-t0:.1f} s")
open('results/r27_08.txt', 'w').write('\n'.join(out) + '\n')
