"""Ronde 21, idee 6: zeefprofiel van de eigen SIQS (opbrengst per |x|/M-bak, grote-priemverdeling, M-variatie) + RSA-100-update."""
import os, sys, time, math, random, re
os.environ['SIQS_DEBUG'] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import siqs
from siqs import params, knuth_schroeppel, factor_base, zeef, worker, random_semiprime
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

class Q:
    def __init__(s): s.items = []
    def put(s, it): s.items.append(it)
class Stop:
    def __init__(s, t0, budget): s.t0, s.b = t0, budget
    def is_set(s): return time.time() - s.t0 > s.b

def run(N, Mfac, budget, seed=11):
    digits = len(str(N)); F0, M0, s0 = params(digits); M = int(M0 * Mfac)
    smallp = zeef(5000); k = knuth_schroeppel(N, smallp); kN = k * N
    fb, tsq = factor_base(kN, F0); F = len(fb); pmax = fb[-1]
    lp_bound = min(pmax * pmax, pmax * 100)
    q = Q(); t0 = time.time(); st = Stop(t0, budget)
    worker(0, N, kN, k, fb, tsq, M, s0, lp_bound, 1.5, seed, q, st)
    dt = time.time() - t0
    rels = []; npoly = 0
    for wid, batch, np_ in q.items:
        npoly = max(npoly, np_); rels.extend(batch)
    return dict(M=M, F=F, pmax=pmax, k=k, kN=kN, lp=lp_bound, dt=dt, npoly=npoly, rels=rels)

RHO_TAB = {1: 1.0, 2: 3.0685e-1, 3: 4.8608e-2, 4: 4.9109e-3, 5: 3.5472e-4, 6: 1.9650e-5, 7: 8.7457e-7, 8: 3.2321e-8, 9: 1.0162e-9, 10: 2.7702e-11}
def dickman(u):
    if u <= 1: return 1.0
    k = int(math.floor(u)); f = u - k
    if k + 1 not in RHO_TAB: return 0.0
    return math.exp(math.log(RHO_TAB[k]) * (1 - f) + math.log(RHO_TAB[k + 1]) * f)

N, p_, q_ = random_semiprime(60, random.Random(67))
P(f"N = {N} (60 cijfers)")
budget = 14.0
res = {}
for fac in (1.0, 0.5, 2.0):
    r = run(N, fac, budget); res[fac] = r
    nf = sum(1 for x in r['rels'] if x[2] == 1); npart = len(r['rels']) - nf
    P(f"M×{fac}: M={r['M']} F={r['F']} pmax={r['pmax']} k={r['k']}  {r['dt']:.1f} s, {r['npoly']} polynomen ({1000*r['dt']/max(1,r['npoly']):.2f} ms/poly), "
      f"vol {nf} ({nf/r['dt']:.1f}/s, {nf/max(1,r['npoly']):.4f}/poly), partieel {npart} ({npart/r['dt']:.1f}/s)")

# --- profiel bij M×1 ---
r = res[1.0]; M = r['M']; kN = r['kN']; pmax = r['pmax']
bins_f = [0]*10; bins_p = [0]*10
for rel in r['rels']:
    X, exps, Lp, a, b, x = rel[:6]
    i = min(9, int(abs(x) / M * 10))
    if Lp == 1: bins_f[i] += 1
    else: bins_p[i] += 1
P("\nProfiel |x|/M (bakken van 0,1), M×1:")
P("  bak    vol  part   vol/verwacht(Dickman)   gem |g|/V")
V = M * math.sqrt(kN / 2)
tot_pred = 0; preds = []
for i in range(10):
    # gemiddelde ρ over de bak: |g(x)|/V ≈ |2 (x/M)² − 1|
    acc = 0; n = 50
    for j in range(n):
        xi = (i + (j + 0.5) / n) / 10
        g = abs(2 * xi * xi - 1) * V
        if g < 2: g = 2
        acc += dickman(math.log(g) / math.log(pmax))
    preds.append(acc / n)
sp = sum(preds); sf = sum(bins_f)
for i in range(10):
    xi = (i + 0.5) / 10
    P(f"  {i/10:.1f}-{(i+1)/10:.1f}  {bins_f[i]:5d} {bins_p[i]:5d}   {bins_f[i]/(sf*preds[i]/sp) if preds[i] > 0 else float('nan'):6.2f}                 {abs(2*xi*xi-1):.2f}")
P(f"  totaal vol {sf}, Dickman-vorm genormaliseerd op totaal; piek verwacht bij |x|/M = 1/√2 = 0,71 (|g| → 0)")
# grote-priemverdeling
lps = [rel[2] for rel in r['rels'] if rel[2] > 1]
from collections import Counter
cnt = Counter(lps)
nb = 8
edges = [pmax * (r['lp'] / pmax) ** (i / nb) for i in range(nb + 1)]
P(f"\nGrote priemen (pmax={pmax}, LP<{r['lp']}): log-bakken van Lp/pmax, partiëlen, unieke Lp, combinaties (n−1 per Lp):")
for i in range(nb):
    lo, hi = edges[i], edges[i + 1]
    sel = [(L, c) for L, c in cnt.items() if lo <= L < hi]
    npart = sum(c for _, c in sel); nuni = len(sel); ncomb = sum(c - 1 for _, c in sel)
    P(f"  {lo/pmax:6.2f}–{hi/pmax:6.2f}×pmax  part {npart:5d}  uniek {nuni:5d}  comb {ncomb:4d}  comb/part {ncomb/max(1,npart):.3f}")
# --- M-variatie: relaties per seconde, met partiëlen gewogen via verjaardag ---
P("\nM-variatie (zelfde N, 14 s per run, 1 proces, nice-10 run + andere agent ernaast → timing ±20 %):")
for fac in (0.5, 1.0, 2.0):
    r2 = res[fac]; nf = sum(1 for x in r2['rels'] if x[2] == 1); npart = len(r2['rels']) - nf
    u = math.log(r2['M'] * math.sqrt(kN / 2) * 0.609) / math.log(pmax)
    P(f"  M×{fac}: u={u:.2f} ρ={dickman(u):.2e}  vol/s {nf/r2['dt']:.2f}  part/s {npart/r2['dt']:.1f}  vol/poly {nf/max(1,r2['npoly']):.4f}  ms/poly {1000*r2['dt']/max(1,r2['npoly']):.2f}")
# fit ms/poly = c0 + c1*M
Ms = [res[f]['M'] for f in (0.5, 1.0, 2.0)]; Ts = [1000 * res[f]['dt'] / max(1, res[f]['npoly']) for f in (0.5, 1.0, 2.0)]
n = 3; mx = sum(Ms)/n; my = sum(Ts)/n
c1 = sum((a-mx)*(b-my) for a, b in zip(Ms, Ts)) / sum((a-mx)**2 for a in Ms); c0 = my - c1 * mx
P(f"  fit ms/poly = {c0:.3f} + {1e6*c1:.3f}·M/10⁶  → vaste kost per polynoom {c0:.2f} ms, zeef {c1*1e6:.2f} ns/positie")
# optimum M volgens Dickman × tijd
P("  model relaties/s ∝ 2M·ρ(u(M)) / (c0 + c1·M):")
best = None
for Mx in [2**k for k in range(13, 20)]:
    u = math.log(Mx * math.sqrt(kN / 2) * 0.609) / math.log(pmax)
    rate = 2 * Mx * dickman(u) / (c0 / 1000 + c1 / 1000 * Mx)
    P(f"    M={Mx:7d}  u={u:.2f}  rel/s(model) {rate:.3f}")
    if best is None or rate > best[1]: best = (Mx, rate)
P(f"  optimum model: M={best[0]} (huidig {M}); winst {best[1]/(2*M*dickman(math.log(M*math.sqrt(kN/2)*0.609)/math.log(pmax))/(c0/1000+c1/1000*M)):.2f}×")

# --- RSA-100-update ---
P("\nRSA-100-run (results/siqs_rsa100.txt):")
rows = []
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'siqs_rsa100.txt')):
    m = re.match(r'\s*([\d.]+)s\s+rel (\d+)/(\d+)\s+\(vol (\d+), gecombineerd (\d+), partieel (\d+), polynomen (\d+)\)', line)
    if m: rows.append(dict(t=float(m[1]), rel=int(m[2]), need=int(m[3]), vol=int(m[4]), comb=int(m[5]), part=int(m[6]), poly=int(m[7])))
need = rows[-1]['need']
# kleinste kwadraten rel = α t + β t²
S11 = sum(r['t']**2 for r in rows); S12 = sum(r['t']**3 for r in rows); S22 = sum(r['t']**4 for r in rows)
b1 = sum(r['rel']*r['t'] for r in rows); b2 = sum(r['rel']*r['t']**2 for r in rows)
det = S11*S22 - S12*S12; al = (b1*S22 - b2*S12)/det; be = (S11*b2 - S12*b1)/det
t_end = (-al + math.sqrt(al*al + 4*be*need)) / (2*be)
start = 19 + 7/60
P(f"  {len(rows)} meetpunten, laatste t={rows[-1]['t']:.0f} s rel {rows[-1]['rel']}/{need}; fit α={al:.4f} β={be:.3e} → zeefeinde {t_end:.0f} s = {t_end/3600:.2f} u ≈ {int((start+t_end/3600)%24):02d}:{int(((start+t_end/3600)*60)%60):02d} UTC (+12–27 min Gauss)")
for r_ in rows: P(f"    t={r_['t']:.0f} echt {r_['rel']} fit {al*r_['t']+be*r_['t']**2:.0f} ({100*(al*r_['t']+be*r_['t']**2-r_['rel'])/r_['rel']:+.1f} %)")
P(f"\nrekentijd totaal {sum(res[f]['dt'] for f in res):.0f} s zeef + setup")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'r21_06.txt'), 'w').write('\n'.join(out) + '\n')
