"""Ronde 28, idee 1: de 26 ontbonden RSA-getallen op de makerlijn in (ln N, ln f) (ronde 26.1: ln f = 1/2 ln N + ln cosh theta, theta = 1/2 ln(q/p);
hier N = m, dus helling 1/2 in plaats van 1/4 bij n = m^2). |rho|, helling, delta_max (lokale maat 23.1/26.1), hoogte h = ln cosh theta per getal,
percentiel van h onder willekeurige oneven semipriemen van dezelfde grootte (continue verdeling: aantal p per d(ln p) is e^u/u, aantal q per p
is ~ N/(p ln(N/p)), dus de dichtheid van u = ln p is ~ 1/(u (ln N - u)): bijna log-uniform; P(theta <= t) = aandeel u >= ln N/2 - t), en vergelijking met de 7 puzzelrijen (exacte percentielen in eigen grootteklasse)."""
import sys, math, time, random
sys.path.insert(0, 'code')
from r17_09_rsa_data import RSA
from r19_common import semipriemen, RIJEN_M
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
L = math.log
def stats(pts):
    n = len(pts); X = [a for a, b in pts]; Y = [b for a, b in pts]
    mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); syy = sum((y-my)**2 for y in Y); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    rho = sxy / math.sqrt(sxx*syy); s = sxy/sxx; c = my - s*mx
    res = [(y - s*x - c)/math.sqrt(1+s*s) for x, y in zip(X, Y)]
    dmax = max(abs(r)/math.hypot(x, y) for r, x, y in zip(res, X, Y))
    return rho, s, c, dmax
def frac_theta_le(lnN, t):
    """P(theta <= t) voor een willekeurige oneven semipriem van grootte N: dichtheid van u = ln p is 1/(u (lnN - u)) op [ln 3, lnN/2];
    primitieve (1/lnN) ln(u/(lnN-u))."""
    G = lambda u: math.log(u/(lnN - u)) / lnN
    half = lnN/2
    return (G(half) - G(half - t)) / (G(half) - G(L(3)))
def trek_theta(lnN, rnd):
    """trek u uit dichtheid 1/(u(lnN-u)) via inverse cdf: v = ln(u/(lnN-u)) uniform op [v0, 0]."""
    v0 = math.log(L(3)/(lnN - L(3))); v = v0 + rnd.random()*(0 - v0)
    u = lnN*math.exp(v)/(1 + math.exp(v)); return lnN/2 - u
pr("# Ronde 28 idee 1: RSA-getallen op de makerlijn. Coordinaten (ln N, ln f), f = (p+q)/2; exact ln f = 1/2 ln N + h, h = ln cosh theta.")
rows = []
for naam, (N, p, q) in RSA.items():
    f = (p+q)//2; th = 0.5*L(q/p); h = L(f) - 0.5*L(N)
    assert abs(h - L(math.cosh(th))) < 1e-9
    pct = frac_theta_le(L(N), th)
    rows.append((naam, L(N), L(f), h, th, pct, len(str(N))))
rows.sort(key=lambda r: r[1])
pts = [(r[1], r[2]) for r in rows]
rho, s, c, dmax = stats(pts)
pr(f"\n26 RSA-getallen in (ln N, ln f): |rho| = {abs(rho):.7f}, helling = {s:.5f} (theorie 1/2), intercept {c:.4f}, delta_max = {dmax:.2e}")
pr(f"{'naam':<9}{'cijf':>5}{'ln N':>9}{'h=ln cosh th':>13}{'theta':>8}{'q/p':>8}{'percentiel h':>13}")
for naam, lnN, lnf, h, th, pct, cf in rows:
    pr(f"{naam:<9}{cf:>5}{lnN:>9.2f}{h:>13.5f}{th:>8.4f}{math.exp(2*th):>8.3f}{100*pct:>12.4f}%")
hs = sorted(r[3] for r in rows); pcts = sorted(r[5] for r in rows)
pr(f"h: min {hs[0]:.5f}, mediaan {hs[13]:.5f}, max {hs[-1]:.5f}; percentiel onder willekeurige semipriemen van gelijke grootte: min {100*pcts[0]:.4f} %, mediaan {100*pcts[13]:.4f} %, max {100*pcts[-1]:.3f} %")
pr(f"alle 26 zitten onder het {100*max(pcts):.2f}e percentiel; {sum(1 for r in rows if r[5] < 0.001)} van 26 onder 0,1 %; kleine-theta-benadering P ~ theta / ((ln N/2)^2 G) met G = (1/ln N) ln((ln N/2)/ln 3): bv. RSA-100 {rows[0][4]/((rows[0][1]/2)**2*(math.log((rows[0][1]/2)/L(3))/rows[0][1])):.2e} tegen exact {rows[0][5]:.2e}")
# vergelijking: 26 willekeurige semipriemen van dezelfde groottes (trek theta uit de continue verdeling) -> |rho|
rnd = random.Random(28); rhos = []; dms = []
for trial in range(200):
    P2 = []
    for naam, lnN, lnf, h, th, pct, cf in rows:
        thr = trek_theta(lnN, rnd)
        P2.append((lnN, lnN/2 + L(math.cosh(thr))))
    r2, s2, c2, d2 = stats(P2); rhos.append(abs(r2)); dms.append(d2)
rhos.sort(); dms.sort()
pr(f"\n200 trekkingen van 26 willekeurige oneven semipriemen met dezelfde groottes: |rho| mediaan {rhos[100]:.5f} (5-95 %: {rhos[10]:.5f}-{rhos[190]:.5f}), delta_max mediaan {dms[100]:.3f}; RSA: |rho| {abs(rho):.7f}, delta_max {dmax:.2e}")
pr(f"P(|rho| >= RSA-waarde) onder toeval: {sum(1 for r in rhos if r >= abs(rho))/200:.3f}")
# puzzelrijen (n = m^2 -> gebruik N = m voor dezelfde coordinaten als hier): exacte percentielen van h in de eigen grootteklasse [m/2, 2m]
S = semipriemen(300000)
pr("\n7 puzzelrijen (N = m): h en exact percentiel van h onder oneven semipriemen in [m/2, 2m]:")
pz = []
for m, p, q in S:
    if m in RIJEN_M:
        h = L((p+q)/2) - 0.5*L(m); V = [L((pp+qq)/2) - 0.5*L(mm) for mm, pp, qq in S if m/2 <= mm <= 2*m]
        pct = sum(1 for v in V if v <= h)/len(V); pz.append((m, h, pct))
        pr(f"  m = {m:>4} ({p}*{q}): h = {h:.4f}, q/p = {q/p:.3f}, percentiel {100*pct:.1f} % (van {len(V)})")
pts7 = [(L(m), L((p+q)/2)) for m, p, q in S if m in RIJEN_M]
r7, s7, c7, d7 = stats(pts7)
pr(f"7 puzzelrijen in (ln m, ln f): |rho| = {abs(r7):.4f}, helling {s7:.4f} (theorie 1/2), delta_max {d7:.3f}; RSA: |rho| {abs(rho):.7f}")
pr(f"RSA h-mediaan {hs[13]:.4f} tegen puzzel h-mediaan {sorted(x[1] for x in pz)[3]:.4f}; RSA percentiel-mediaan {100*pcts[13]:.3f} % tegen puzzel {100*sorted(x[2] for x in pz)[3]:.1f} %")
pr("\nConclusie: sleutelmakers en puzzelmaker zitten op dezelfde onderlijn f ~ N^(1/2) resp. n^(1/4) (h klein), maar om verschillende redenen: RSA eist gelijke bitlengte (q/p < 2, h < ln cosh(ln 2 / 2) = 0.06), de puzzelmaker koos kleine m waar h klein gewoon is (percentiel 11-70 %), terwijl RSA-getallen onder het 0,4e percentiel van willekeurige semipriemen van hun grootte liggen (kleinste priem is daar bijna log-uniform verdeeld); "
   "de lijn zegt niets over f (0 bit boven N, ronde 24.2) en alles over de keuze 'gebalanceerd'.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r28_01.txt', 'w').write('\n'.join(out) + '\n')
