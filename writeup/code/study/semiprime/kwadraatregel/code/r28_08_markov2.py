"""Ronde 28, idee 8: tweede-orde Markov en de gatenstaart. Analyse van results/r28_08_raw.txt (code/r28_08_markov2.c, [10⁸, 6·10⁸)).
Modellen voor P(gat ≥ g) van oneven semipriemen, alle als product van hazards over posities j = 1 … g/2 − 1 (geometrisch: ρ):
  B   (27.8): h(r, j) = P(m+2j semipriem | m ≡ r semipriem)                           — klasse mod 30, geen conditionering op leegte
  B2       : h(r, c, j) met c = klasse van het vorige gat (≤4 / 6–12 / ≥14)             — tweede orde in de gatenreeks
  M_k      : h_k(r, j) = P(m+2j semipriem | m ≡ r, de k posities vóór j leeg)  (j > k; j ≤ k exact)  — positionele Markov-orde k
Gemeten hazards per (r, j, e) met e = aantal lege posities direct vóór j (e ≥ k ⇔ 'laatste k leeg').  De vraag: welke orde reproduceert de staart (g = 40 … 100) binnen 5 %?"""
import math, os, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
N = {}; H = {}; HZ = {}; H2 = {}; N2 = {}
for line in open('results/r28_08_raw.txt'):
    f = line.split()
    if f[0] == 'LO': LO, X, tz = int(f[1]), int(f[3]), float(f[5])
    elif f[0] == 'N': N[int(f[1])] = int(f[2])
    elif f[0] == 'HIST': H[int(f[1])] = [int(v) for v in f[2:]]
    elif f[0] == 'HZ':
        r, j = int(f[1]), int(f[2]); vals = [int(v) for v in f[3:]]; HZ[(r, j)] = [(vals[2*e], vals[2*e+1]) for e in range(len(vals)//2)]
    elif f[0] == 'H2':
        r, c = int(f[1]), int(f[2]); N2[(r, c)] = int(f[3]); vals = [int(v) for v in f[4:]]; H2[(r, c)] = [(vals[2*j], vals[2*j+1]) for j in range(len(vals)//2)]
R = sorted(N); Ntot = sum(N.values()); rho = Ntot / ((X - LO) // 2); JMAX = max(j for _, j in HZ); EMAX = len(HZ[(R[0], 1)]) - 1
GMAX = len(H[R[0]]) - 1
P(f"# Ronde 28 idee 8: hazards van hogere orde op [{LO:.0e}, {X:.0e}): {Ntot} semipriemen, ρ = {rho:.5f}, zeef {tz:.1f} s; JMAX = {JMAX}, e ≤ {EMAX}")
def P_meas(gmin): return sum(sum(h[gmin//2 - 1:]) for h in H.values()) / sum(sum(h) for h in H.values())
def P_meas_r(r, gmin): h = H[r]; return sum(h[gmin//2 - 1:]) / sum(h)
def haz_B(r, j):
    den = sum(d for d, _ in HZ[(r, j)]); num = sum(u for _, u in HZ[(r, j)]); return num / den if den else rho
def haz_Mk(r, j, k):
    if j <= k:   # exact: alle posities vóór j leeg ⇔ e = j−1 (≥ EMAX samengevoegd)
        ee = min(j - 1, EMAX); d, u = HZ[(r, j)][ee]
        if ee == EMAX:   # samengevoegd: neem alle e >= EMAX (dat is al wat het is)
            pass
        return u / d if d else rho
    kk = min(k, EMAX); d = sum(HZ[(r, j)][e][0] for e in range(kk, EMAX + 1)); u = sum(HZ[(r, j)][e][1] for e in range(kk, EMAX + 1))
    return u / d if d else rho
def tail_model(hazfn, gmin, r):
    p = 1.0
    for j in range(1, gmin // 2):
        hj = hazfn(r, j) if j <= JMAX else rho
        p *= (1 - hj)
    return p
def mix(hazfn, gmin): return sum(N[r] * tail_model(hazfn, gmin, r) for r in R) / Ntot
def tail_B2(gmin):
    tot = 0.0
    for (r, c), n in N2.items():
        if not n: continue
        p = 1.0
        for j in range(1, gmin // 2):
            if j <= JMAX:
                d, u = H2[(r, c)][j - 1]; hj = u / d if d else rho
            else: hj = rho
            p *= (1 - hj)
        tot += n * p
    return tot / sum(N2.values())
# hazard-inspectie: h_e(r=11, j) voor e = 0..EMAX bij j = 10, 20: hoe sterk hangt de hazard van de leegte vooraf af?
P("\n[1] hazard P(m+2j semipriem | m ≡ r, e lege posities direct vóór j) voor r = 11 (generiek) en r = 1 (m+2 ≡ 0 mod 3):")
P(f"  {'r':>3} {'j':>3} " + ' '.join(f"{'e='+str(e):>7}" for e in range(EMAX + 1)) + f" {'B':>7}")
for r in (11, 1):
    for j in (2, 5, 10, 20, 40):
        P(f"  {r:>3} {j:>3} " + ' '.join(f"{(u/d if d else float('nan')):>7.4f}" for d, u in HZ[(r, j)]) + f" {haz_B(r, j):>7.4f}")
P("  (e = 8 betekent ≥ 8 lege posities ervoor; de hazard na een lange leegte is de 'echte' staart-hazard)")
# staart
gs = list(range(40, 81, 2))   # 40..80: boven 80 < 100 gebeurtenissen per bin
def slope(fn):
    xs = [g for g in gs if fn(g) > 0]; ys = [math.log(fn(g)) for g in xs]; n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    return -sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
models = [('geom', lambda g: (1 - rho) ** (g//2 - 1)), ('B', lambda g: mix(haz_B, g)), ('B2', tail_B2)]
for k in (1, 2, 3, 5, 8):
    models.append((f'M{k}', lambda g, k=k: mix(lambda r, j: haz_Mk(r, j, k), g)))
P("\n[2] staart P(gat ≥ g): gemeten en verhouding gemeten/model per model:")
P(f"  {'g':>4} {'gemeten':>10} | " + ' '.join(f"{nm:>7}" for nm, _ in models))
for g in (10, 20, 30, 40, 50, 60, 70, 80, 90, 100):
    pm = P_meas(g)
    P(f"  {g:>4} {pm:>10.3e} | " + ' '.join(f"{pm/fn(g):>7.3f}" for _, fn in models))
lm = slope(P_meas); lg = -0.5 * math.log(1 - rho)   # helling van het geometrische model (zoals 27.8)
P(f"\n  staarthelling λ (g = 40..80): gemeten {lm:.5f} = {lm/lg:.3f} × geometrisch (−½ln(1−ρ) = {lg:.5f}); per model λ en aandeel van de extra steilheid (λ − ρ/2) verklaard:")
for nm, fn in models:
    l = slope(fn); P(f"    {nm:>5}: λ = {l:.5f} ({l/lg:.3f} × geom), aandeel {(l - lg)/(lm - lg):+.2f}; max |verhouding − 1| over g = 40..80: {max(abs(P_meas(g)/fn(g) - 1) for g in range(40, 81, 2)):.3f}")
# kleinste orde binnen 5 %
P("\n[3] kleinste positionele orde k met P(gat ≥ g) binnen 5 % voor alle g = 40 … 80 en binnen 5 % van de helling:")
for k in range(1, EMAX + 1):
    fn = lambda g, k=k: mix(lambda r, j: haz_Mk(r, j, k), g)
    mx = max(abs(P_meas(g)/fn(g) - 1) for g in range(40, 81, 2)); l = slope(fn)
    P(f"    k = {k}: max afwijking {mx:.3f}, helling {l/lg:.3f} × ρ/2 (gemeten {lm/lg:.3f}){'   ← binnen 5 %' if mx < 0.05 and abs(l/lm - 1) < 0.05 else ''}")
# [5] exacte hazard h*(r,j) = P(gat = 2j | gat ≥ 2j, r) uit het histogram tegen h_B(r,j) en h_{e≥8}(r,j): hoe lang blijft de hazard stijgen met de leegte?
P("\n[5] exacte hazard h*(j) = P(gat = 2j | gat ≥ 2j) (alle klassen samen) tegen de klasse-hazard B en de e≥8-hazard, als verhouding h*/h_B en h_{e≥8}/h_B:")
def hstar(r, j):
    h = H[r]; tail = sum(h[j-1:]); return h[j-1] / tail if tail else float('nan')
P(f"  {'j':>3} {'g=2j':>5} {'h*':>8} {'h_B':>8} {'h*/h_B':>7} {'h_e8/h_B':>9} {'n(gat≥2j)':>10}")
for j in (2, 3, 5, 8, 10, 15, 20, 25, 30, 35, 40, 45, 50):
    wB = sum(N[r] * haz_B(r, j) for r in R) / Ntot
    ntail = sum(sum(H[r][j-1:]) for r in R); hs = sum(H[r][j-1] for r in R) / ntail
    # gewogen e>=8-hazard: gewicht = aantal in de staart per klasse
    w8 = sum(sum(H[r][j-1:]) * haz_Mk(r, j, EMAX) for r in R) / ntail
    P(f"  {j:>3} {2*j:>5} {hs:>8.4f} {wB:>8.4f} {hs/wB:>7.3f} {w8/wB:>9.3f} {ntail:>10}")
P("  (h*/h_B > 1 en stijgend met j: de hazard blijft toenemen met de lengte van de leegte tot ver voorbij e = 8; dat is het geheugen dat lage-orde-modellen missen)")
# per klasse voor M8 en B2
P("\n[4] per klasse r: staarthelling gemeten / M8 / B2 (× ρ/2):")
for r in R:
    lr = slope(lambda g, r=r: P_meas_r(r, g)); l8 = slope(lambda g, r=r: tail_model(lambda rr, j: haz_Mk(rr, j, EMAX), g, r))
    P(f"    r = {r:>2}: gemeten {lr/lg:.3f}, M8 {l8/lg:.3f}")
P("\nLezing: zie r28_p08.md. Bekende theorie: Gallagher/Cramér (Poisson-gaten); de positionele Markov-hazards zijn een eigen constructie; één bereik, g ≤ 100, j ≤ 50 (daarboven hazard = ρ).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_08.txt', 'w').write('\n'.join(out) + '\n')
