"""Ronde 29, idee 9: klasse-afhankelijke staarthelling. Data: results/r28_08_raw.txt (code/r28_08_markov2.c, [10⁸, 6·10⁸)): per klasse r (mod 30)
het gatenhistogram en de positionele hazards h(r, j, e) (e = aantal lege posities direct vóór positie j, e ≤ 8).
Stelling: in elk model waarin de hazard alleen van (r, j, e) afhangt is de hazardrij in j periodiek met periode 15 (m + 2j doorloopt alle oneven
restklassen mod 30), zodat de asymptotische staarthelling −(1/30)·Σ_{periode} ln(1 − h) voor álle klassen dezelfde is; klasseverschillen in de gemeten
helling (1,14–1,48 in 27.8, 1,01–1,20 in 28.8 voor g = 40..80) kunnen dan alleen eindige-g-fase-effecten of ruis zijn. Toets: (1) per klasse de
model-staart M8 fitten op g = 40..80 als bij de meting; (2) bootstrap-standaardfout van de gemeten helling per klasse uit de bin-tellingen (Poisson);
(3) asymptotische helling uit de periodieke hazard per klasse (moet gelijk zijn); (4) fase-effect: P(gat ≥ g | r)/P_gem(gat ≥ g) voor g = 40, 60, 80."""
import math, os, time, random
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
N = {}; H = {}; HZ = {}
for line in open('results/r28_08_raw.txt'):
    f = line.split()
    if f[0] == 'LO': LO, X = int(f[1]), int(f[3])
    elif f[0] == 'N': N[int(f[1])] = int(f[2])
    elif f[0] == 'HIST': H[int(f[1])] = [int(v) for v in f[2:]]
    elif f[0] == 'HZ':
        r, j = int(f[1]), int(f[2]); vals = [int(v) for v in f[3:]]; HZ[(r, j)] = [(vals[2*e], vals[2*e+1]) for e in range(len(vals)//2)]
R = sorted(N); Ntot = sum(N.values()); rho = Ntot / ((X - LO) // 2); JMAX = max(j for _, j in HZ); EMAX = len(HZ[(R[0], 1)]) - 1
lg = -0.5 * math.log(1 - rho)
P(f"# Ronde 29 idee 9: klasse-afhankelijke staarthelling op [{LO:.0e}, {X:.0e}): {Ntot} semipriemen, ρ = {rho:.5f}, geometrische helling ρ/2-equivalent λ_g = −½ln(1−ρ) = {lg:.5f}")
def haz_Mk(r, j, k=EMAX):
    if j <= k:
        ee = min(j - 1, EMAX); d, u = HZ[(r, j)][ee]; return u / d if d else rho
    d = sum(HZ[(r, j)][e][0] for e in range(k, EMAX + 1)); u = sum(HZ[(r, j)][e][1] for e in range(k, EMAX + 1)); return u / d if d else rho
def tail_model(r, gmin, k=EMAX):
    p = 1.0
    for j in range(1, gmin // 2): p *= (1 - (haz_Mk(r, j, k) if j <= JMAX else rho))
    return p
def P_meas_r(r, gmin): h = H[r]; return sum(h[gmin//2 - 1:]) / sum(h)
gs = list(range(40, 81, 2))
def slope_from(fn):
    xs = [g for g in gs if fn(g) > 0]; ys = [math.log(fn(g)) for g in xs]; n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    return -sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
# (3) asymptotische helling uit periodieke hazard: gebruik de e≥8-hazard voor j in de laatste volledige periode binnen JMAX (j = 31..45 ↔ 15 posities)
P("\n[1] per klasse: gemeten helling (g = 40..80) met bootstrap-se, model M8 op dezelfde g's, en asymptotische helling uit de periodieke e≥8-hazard (j = 31..45), alle × λ_g:")
P(f"  {'r':>3} {'N_r':>9} {'gemeten':>8} {'se':>6} {'M8':>7} {'asympt':>7} {'P(≥40)/gem':>10} {'P(≥60)/gem':>10} {'P(≥80)/gem':>10} {'n(≥80)':>7}")
rnd = random.Random(29); pm_all = {g: sum(sum(H[r][g//2-1:]) for r in R) / sum(sum(H[r]) for r in R) for g in (40, 60, 80)}
res = {}
for r in R:
    h = H[r]; lm = slope_from(lambda g, r=r: P_meas_r(r, g))
    # bootstrap: Poisson-resampling van de bins ≥ 40
    bs = []
    for _ in range(60):
        hb = h[:]
        for b in range(19, len(hb)):
            lam = hb[b]
            # Poisson-trekking
            if lam > 50: hb[b] = max(0, int(round(rnd.gauss(lam, math.sqrt(lam)))))
            else:
                L_ = math.exp(-lam); k = 0; pp = rnd.random()
                while pp > L_ and k < 10*lam + 20: pp *= rnd.random(); k += 1
                hb[b] = k
        def pm(g, hb=hb): return sum(hb[g//2-1:]) / sum(hb)
        try: bs.append(slope_from(pm))
        except (ValueError, ZeroDivisionError): pass
    se = math.sqrt(sum((b - sum(bs)/len(bs))**2 for b in bs) / (len(bs)-1)) if len(bs) > 2 else float('nan')
    l8 = slope_from(lambda g, r=r: tail_model(r, g))
    per = [haz_Mk(r, j) for j in range(31, 46)]; la = -sum(math.log(1 - x) for x in per) / 30.0
    rel = {g: P_meas_r(r, g) / pm_all[g] for g in (40, 60, 80)}
    res[r] = (lm/lg, se/lg, l8/lg, la/lg)
    P(f"  {r:>3} {N[r]:>9} {lm/lg:>8.3f} {se/lg:>6.3f} {l8/lg:>7.3f} {la/lg:>7.3f} {rel[40]:>10.3f} {rel[60]:>10.3f} {rel[80]:>10.3f} {sum(h[39:]):>7}")
vals = [v[0] for v in res.values()]; ses = [v[1] for v in res.values()]; m8 = [v[2] for v in res.values()]; la_ = [v[3] for v in res.values()]
mean = sum(vals)/len(vals); sd = math.sqrt(sum((v-mean)**2 for v in vals)/(len(vals)-1)); mse = math.sqrt(sum(s*s for s in ses)/len(ses))
chi2 = sum(((v - mean)/s)**2 for v, s in zip(vals, ses))
P(f"\n  gemeten hellingen: gemiddelde {mean:.3f}, spreiding tussen klassen sd {sd:.3f}, typische bootstrap-se {mse:.3f}; χ² van 'alle klassen gelijk' = {chi2:.1f} bij {len(vals)-1} vrijheidsgraden")
P(f"  M8-model per klasse: {min(m8):.3f} … {max(m8):.3f} (sd {math.sqrt(sum((v-sum(m8)/len(m8))**2 for v in m8)/(len(m8)-1)):.3f}); asymptotisch uit de periodieke hazard: {min(la_):.4f} … {max(la_):.4f} (moet klasse-onafhankelijk zijn: spreiding = schatfout van de hazards bij j = 31..45)")
# (4) fase-effect: hoeveel van de spreiding bij g = 40..80 komt uit de beginfase (eerste 15 posities) tegen de staart? Vergelijk P_model(≥40|r)/P_model(≥40|gem) met gemeten
P("\n[2] fase-effect: de klasse bepaalt welke posities (3- en 5-vouden op m+2, m+4, …) eerst komen; vergelijk per klasse de gemeten verhouding P(gat ≥ 40 | r)/P(gat ≥ 40) met het M8-model:")
pm40 = sum(N[r] * tail_model(r, 40) for r in R) / Ntot; pm80 = sum(N[r] * tail_model(r, 80) for r in R) / Ntot
P("  " + ', '.join(f"r={r}: {P_meas_r(r,40)/pm_all[40]:.2f}/{tail_model(r,40)/pm40:.2f}" for r in R))
P("  (gemeten/model; verhoudingen bij g = 80: " + ', '.join(f"r={r}: {P_meas_r(r,80)/pm_all[80]:.2f}/{tail_model(r,80)/pm80:.2f}" for r in R) + ")")
# welke posities zijn 3-/5-vouden: voor klasse r is m+2j ≡ 0 mod 3 ⇔ j ≡ −r/2 mod 3 ; mod 5 ⇔ j ≡ −r/2 mod 5 (inverse van 2)
P("\n[3] structuur: positie j is een 3-voud ⇔ j ≡ (−r)·2⁻¹ ≡ r (mod 3) [2⁻¹ ≡ 2 mod 3 → j ≡ −2r ≡ r mod 3]; 5-voud ⇔ j ≡ (−r)·3 ≡ 2r (mod 5). Eerste 3-voud-positie j₃ en 5-voud-positie j₅ per klasse en de gemeten P(gat ≥ 40 | r)/gemiddelde:")
for r in R:
    j3 = next(j for j in range(1, 4) if (r + 2*j) % 3 == 0); j5 = next(j for j in range(1, 6) if (r + 2*j) % 5 == 0)
    P(f"  r = {r:>2}: j₃ = {j3}, j₅ = {j5}; P(≥40|r)/gem = {P_meas_r(r,40)/pm_all[40]:.3f}, gemeten helling {res[r][0]:.3f}")
P("\nLezing: zie r29_p09.md. Bekende theorie: Cramér/Gallagher; de periodiciteitsstelling is elementair. Eén bereik; hellingen uit g = 40..80 (boven 80 < 100 gebeurtenissen per bin).")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r29_09.txt', 'w').write('\n'.join(out) + '\n')
