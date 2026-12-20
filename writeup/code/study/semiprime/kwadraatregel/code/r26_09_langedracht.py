"""Ronde 26, idee 9: lange-dracht-variantie van semipriemtellingen tot 10⁹ (ruwe venstertellingen uit code/r26_09_langedracht.c).
Per venster H: var/gem van de tellingen, ruw en kwadratisch gedetrend (over de vensterindex), voor oneven semipriemen p<q en voor oneven priemen op dezelfde intervallen
[10⁷, 10⁸) en [10⁸, 10⁹). Vergelijking: priemen volgen (Montgomery–Soundararajan, bekend) var/gem ≈ (ln(X/H) − γ − ln 2π)/ln X; voor semipriemen fit var/gem = α − β·ln H."""
import os, math, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
import sys; sys.path.insert(0, 'code')
from r14_common import priemen
PRS = [p for p in priemen(40000) if p > 2]
def rho_s(x):   # semipriemen p<q per geheel getal: Σ_{3≤p≤√x} 1/(p ln(x/p)) (li-model-afgeleide)
    return sum(1 / (p * math.log(x / p)) for p in PRS if p * p <= x)
def rho_p(x): return 1 / math.log(x)
GRID = {}
def rho_grid(rho, LO, HI):
    key = (rho.__name__, LO)
    if key not in GRID:
        G = 4096; xs = [LO + (HI - LO) * (i + 0.5) / G for i in range(G)]; GRID[key] = (xs, [rho(x) for x in xs])
    return GRID[key]
def model_var(c, LO, H, rho):
    """residu-variantie t.o.v. de li-dichtheid: E_j ∝ ρ(midden_j) (lineair geïnterpoleerd op een rooster van 4096), geschaald op Σc."""
    n = len(c); xs, ys = rho_grid(rho, LO, LO + n * H); G = len(xs); dx = xs[1] - xs[0]
    def r(x):
        t = (x - xs[0]) / dx; i = int(t)
        if i < 0: return ys[0]
        if i >= G - 1: return ys[-1]
        return ys[i] + (ys[i + 1] - ys[i]) * (t - i)
    E = [r(LO + (j + 0.5) * H) for j in range(n)]; sc = sum(c) / sum(E); E = [e * sc for e in E]
    return sum((v - e) ** 2 for v, e in zip(c, E)) / (n - 1)
def detrend_var(c):
    n = len(c); mu = sum(c) / n
    xs = [(j - (n - 1) / 2) for j in range(n)]; x2 = [x * x for x in xs]; m2 = sum(x2) / n
    sxx = sum(x * x for x in xs); s22 = sum((w - m2) ** 2 for w in x2); sx2 = sum(x * (w - m2) for x, w in zip(xs, x2))
    r1 = sum(x * (v - mu) for x, v in zip(xs, c)); r2 = sum((w - m2) * (v - mu) for w, v in zip(x2, c))
    det = sxx * s22 - sx2 * sx2; b1 = (r1 * s22 - sx2 * r2) / det; b2 = (sxx * r2 - sx2 * r1) / det
    res = [v - mu - b1 * x - b2 * (w - m2) for x, w, v in zip(xs, x2, c)]
    var_raw = sum((v - mu) ** 2 for v in c) / (n - 1); var_q = sum(r * r for r in res) / (n - 3)
    return mu, var_raw, var_q
P("# Ronde 26 idee 9: var/gem van venstertellingen, oneven semipriemen p<q tegen oneven priemen, gesegmenteerde zeef (code/r26_09_langedracht.c)")
for fn, LO, HI in (('results/r26_09_raw_1e8.txt', 10 ** 7, 10 ** 8), ('results/r26_09_raw_1e9.txt', 10 ** 8, 10 ** 9)):
    X = math.sqrt(LO * HI); lnX = math.log(X)
    data = {}
    for line in open(fn):
        t = line.split()
        if t[0] in ('SEMI', 'PRIEM'): data[(t[0], int(t[1]))] = [int(v) for v in t[2:]]
        elif t[0] == 'LO': P(f"\n=== [{LO:.0e}, {HI:.0e}): zeeftijd {float(t[5]):.1f} s; X = {X:.2e}, ln X = {lnX:.2f}")
    Hs = sorted(h for k, h in data if k == 'SEMI')
    P(f"  {'H':>8} {'vensters':>8} | semi: {'gem':>9} {'var/gem ruw':>11} {'kw.detr':>8} {'li-detr':>8} | priem: {'gem':>8} {'var/gem ruw':>11} {'kw.detr':>8} {'li-detr':>8} {'MS-voorsp':>9}")
    rows = []
    for H in Hs:
        cs = data[('SEMI', H)]; cp = data[('PRIEM', H)]
        mu_s, vr_s, vq_s = detrend_var(cs); mu_p, vr_p, vq_p = detrend_var(cp)
        vm_s = model_var(cs, LO, H, rho_s); vm_p = model_var(cp, LO, H, rho_p)
        ms = (math.log(X / H) - 0.5772156649 - math.log(2 * math.pi)) / lnX
        P(f"  {H:>8} {len(cs):>8} | {mu_s:>15.1f} {vr_s/mu_s:>11.3f} {vq_s/mu_s:>8.3f} {vm_s/mu_s:>8.3f} | {mu_p:>14.1f} {vr_p/mu_p:>11.3f} {vq_p/mu_p:>8.3f} {vm_p/mu_p:>8.3f} {ms:>9.3f}")
        rows.append((H, vm_s / mu_s, vm_p / mu_p, ms, vq_s / mu_s, vq_p / mu_p))
    # fit var/gem = α − β ln H over H ≥ 1000 (semi) en vergelijking met MS-helling 1/ln X (priem)
    sel = [r for r in rows if 1000 <= r[0] <= 200000 and len(data[('SEMI', r[0])]) >= 400]
    def fit(idx):
        n = len(sel); xs = [math.log(r[0]) for r in sel]; ys = [r[idx] for r in sel]; mx = sum(xs) / n; my = sum(ys) / n
        b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs); return my - b * mx, -b
    a_s, b_s = fit(1); a_p, b_p = fit(2)
    P(f"  fit var/gem (li-gedetrend) = α − β·ln H over H = {sel[0][0]} … {sel[-1][0]} (≥ 400 vensters): semipriemen β = {b_s:.4f} (α = {a_s:.3f}); priemen β = {b_p:.4f} tegen MS 1/ln X = {1/lnX:.4f}; verhouding β_semi/β_priem = {b_s/b_p:.2f}")
    a_s2, b_s2 = fit(4); a_p2, b_p2 = fit(5)
    P(f"  idem kwadratisch gedetrend: semipriemen β = {b_s2:.4f}, priemen β = {b_p2:.4f}")
    # schaalwet in H: halvering van var/gem?
    P(f"  semipriemen (li-gedetrend): var/gem van {rows[0][1]:.3f} (H = {rows[0][0]}) naar {sel[-1][1]:.3f} (H = {sel[-1][0]}); priemen van {rows[0][2]:.3f} naar {sel[-1][2]:.3f} (MS {rows[0][3]:.3f} → {sel[-1][3]:.3f})")
P("\nLezing. Semipriemen zijn op elke schaal sub-Poisson, maar hun var/gem daalt met H veel trager dan bij priemen: de helling β per e-voud in H is 2,5–4× kleiner dan de priemhelling (0,014–0,023 tegen 0,050–0,055),")
P("die zelf op 0,95–0,98 van de Montgomery–Soundararajan-waarde 1/ln X ligt (controle in dezelfde zeef). De lange-dracht-'stijfheid' van semipriemen is dus zwak: hun sub-Poisson-½ is bijna")
P("volledig korte-afstand-uitsluiting (24.9, 25.9), terwijl bij priemen de lange-dracht-anticorrelatie (li-fluctuaties) blijft doorwerken. Detrending: kwadratisch in de vensterindex faalt boven")
P("H ≈ 2·10⁵ (var/gem stijgt weer: restdrift van ρ(x)); detrending op de li-dichtheid ρ(x) houdt het vlak tot ≈ 10⁶; daarboven < 900 vensters en ±10 %.")
P("Bekende theorie: Montgomery–Soundararajan 2004 (priemen), Gallagher; nieuw is de meting van de semipriem-helling tot 10⁹.")
P(f"\nrekentijd analyse {time.time()-t0:.1f} s")
open('results/r26_09.txt', 'w').write('\n'.join(out) + '\n')
