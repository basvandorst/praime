"""Ronde 20, idee 6: RSA-100-run bijstellen (herfit op alle meetpunten), zeefrendement tegen Dickman, aandeel polynoomwissels (C-zeef los getimed)."""
import re, math, sys, time, ctypes, random, os
from fractions import Fraction as Fr
sys.path.insert(0, 'code')
from r14_common import los_op
t0 = time.time()
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def lees(pad):
    hdr = None; rows = []; fin = None
    for line in open(pad):
        m = re.match(r'N=(\d+) \((\d+) cijfers\) k=(\d+) F=(\d+) pmax=(\d+) M=(\d+) s=(\d+) LP<(\d+)', line)
        if m: hdr = dict(N=int(m[1]), cijfers=int(m[2]), k=int(m[3]), F=int(m[4]), pmax=int(m[5]), M=int(m[6]), s=int(m[7]), LP=int(m[8])); rows = []; continue
        m = re.match(r'\s*([\d.]+)s\s+rel (\d+)/(\d+)\s+\(vol (\d+), gecombineerd (\d+), partieel (\d+), polynomen (\d+)\)', line)
        if m: rows.append(dict(t=float(m[1]), rel=int(m[2]), need=int(m[3]), vol=int(m[4]), comb=int(m[5]), part=int(m[6]), poly=int(m[7]))); continue
        m = re.match(r'\s*klaar: ([\d.]+) s \(zeef ([\d.]+), lin\.alg\. ([\d.]+)\); relaties (\d+) uit (\d+) polynomen; factor (\d+)', line)
        if m: fin = dict(t=float(m[1]), zeef=float(m[2]), la=float(m[3]), rels=int(m[4]), poly=int(m[5]), factor=int(m[6]))
    return hdr, rows, fin

hdr, rows, fin = lees('results/siqs_rsa100.txt')
hdr84, rows84, fin84 = lees('results/siqs_lang.txt')
need = rows[-1]['need']
P(f"RSA-100-run om {time.strftime('%H:%M', time.gmtime())} UTC: {len(rows)} meetpunten, laatste t = {rows[-1]['t']:.0f} s, rel {rows[-1]['rel']}/{need}" + (f", KLAAR: factor {fin['factor']}" if fin else ""))
for r in rows:
    P(f"  t={r['t']:8.1f}  rel={r['rel']:6d} vol={r['vol']:5d} comb={r['comb']:5d} part={r['part']:6d} poly={r['poly']:9d}  vol/t={r['vol']/r['t']:.4f}  comb/part²={r['comb']/r['part']**2:.3e}")

# --- 1. herfit rel = α t + β t² op alle punten; vergelijk met de fit van ronde 19 op de eerste drie
def fit(rs):
    A = [[Fr(r['t']), Fr(r['t'])**2] for r in rs]; y = [Fr(r['rel']) for r in rs]
    return [float(v) for v in los_op(A, y)]
def eind(al, be, need): return (-al + math.sqrt(al*al + 4*be*need)) / (2*be)
al3, be3 = fit(rows[:3]); alN, beN = fit(rows)
t3 = eind(al3, be3, need); tN = eind(alN, beN, need)
P(f"\n1. Fit rel = α·t + β·t²: eerste 3 punten α={al3:.4f} β={be3:.3e} → zeefeinde {t3:.0f} s = {t3/3600:.2f} u; alle {len(rows)} punten α={alN:.4f} β={beN:.3e} → {tN:.0f} s = {tN/3600:.2f} u")
for r in rows:
    P(f"    t={r['t']:.0f}: fit3 {al3*r['t']+be3*r['t']**2:.0f}, fitN {alN*r['t']+beN*r['t']**2:.0f}, echt {r['rel']} ({100*((alN*r['t']+beN*r['t']**2)/r['rel']-1):+.1f} %)")
# model 2: vol lineair, comb = c·part², part lineair
a_vol = sum(r['vol']*r['t'] for r in rows)/sum(r['t']**2 for r in rows)
g_part = sum(r['part']*r['t'] for r in rows)/sum(r['t']**2 for r in rows)
c_comb = sum(r['comb']*r['part']**2 for r in rows)/sum(r['part']**4 for r in rows)
def m2(t): return a_vol*t + c_comb*(g_part*t)**2
lo, hi = 0.0, 1e7
while hi - lo > 1:
    mid = (lo+hi)/2
    if m2(mid) < need: lo = mid
    else: hi = mid
P(f"   model vol+comb: vol={a_vol:.4f}·t, part={g_part:.3f}·t, comb={c_comb:.3e}·part² → zeefeinde {lo:.0f} s = {lo/3600:.2f} u")
start = 19 + 7/60
for naam, tt in (("kwadratisch, alle punten", tN), ("vol+comb", lo)):
    u = (start + tt/3600) % 24
    P(f"   {naam}: zeef klaar ≈ {int(u):02d}:{int((u%1)*60):02d} UTC, plus Gauss 12–27 min")
P(f"   ronde 19 (3 punten) voorspelde 11,0–12,8 u; nu {min(tN,lo)/3600:.1f}–{max(tN,lo)/3600:.1f} u")
if fin: P(f"   ECHT: zeef {fin['zeef']:.0f} s = {fin['zeef']/3600:.2f} u, lin.alg. {fin['la']:.0f} s, {fin['poly']} polynomen")

# --- 2. zeefrendement tegen Dickman
RHO_TAB = {1: 1.0, 2: 3.0685e-1, 3: 4.8608e-2, 4: 4.9109e-3, 5: 3.5472e-4, 6: 1.9650e-5, 7: 8.7457e-7, 8: 3.2321e-8, 9: 1.0162e-9, 10: 2.7702e-11, 11: 6.4442e-13, 12: 1.2938e-14}
def dickman(u):
    """ρ(u) uit de standaardtabel (Dickman), log-lineair geïnterpoleerd tussen gehele u."""
    if u <= 1: return 1.0
    k = int(math.floor(u)); fr = u - k
    return math.exp((1-fr)*math.log(RHO_TAB[k]) + fr*math.log(RHO_TAB[k+1]))
kN = hdr['k'] * hdr['N']; M = hdr['M']; pmax = hdr['pmax']
V = M * math.sqrt(kN / 2)        # max |g(x)| op [-M, M]
# gemiddelde |g|: g ∝ (2t²−1)·V op t ∈ [−1,1]
avg = sum(abs(2*((i+0.5)/1000*2-1)**2 - 1) for i in range(1000)) / 1000
lnV = math.log(V); u_max = lnV / math.log(pmax); u_avg = (lnV + math.log(avg)) / math.log(pmax)
rho_max = dickman(u_max); rho_avg = dickman(u_avg)
gem_vol_per_poly = rows[-1]['vol'] / rows[-1]['poly']
P(f"\n2. Dickman: |g| ≤ V = M·√(kN/2) = 10^{math.log10(V):.1f}, gemiddeld |g| = {avg:.3f}·V; u = ln|g|/ln pmax = {u_max:.2f} (max) / {u_avg:.2f} (gem.)")
P(f"   ρ(u) = {rho_max:.2e} / {rho_avg:.2e}; verwachte volle relaties per polynoom 2M·ρ = {2*M*rho_max:.2e} / {2*M*rho_avg:.2e}; gemeten vol/poly = {gem_vol_per_poly:.2e} (incl. factorbasis op halve priemen, multiplier k={hdr['k']}, slack)")
P(f"   verhouding gemeten/Dickman(gem.) = {gem_vol_per_poly/(2*M*rho_avg):.2f}")
kN84 = hdr84['k']*hdr84['N']; V84 = hdr84['M']*math.sqrt(kN84/2); u84 = (math.log(V84)+math.log(avg))/math.log(hdr84['pmax'])
r84 = rows84[-1]
P(f"   84 cijfers: u = {u84:.2f}, ρ = {dickman(u84):.2e}, verwacht {2*hdr84['M']*dickman(u84):.2e}, gemeten {r84['vol']/r84['poly']:.2e}, verhouding {r84['vol']/r84['poly']/(2*hdr84['M']*dickman(u84)):.2f}")
P(f"   (bekende theorie: Dickman/Canfield–Erdős–Pomerance; tabelwaarden ρ(k) log-lineair geïnterpoleerd; de rest-afwijking komt van de halve factorbasis (alleen (kN|p)=1), de multiplier en de |g|-verdeling)")

# --- 3. tijd per polynoom: C-zeef, scan en wortelupdate los getimed met de RSA-100-parameters
sys.path.insert(0, 'code'); import siqs as SQ
fb, tsq = SQ.factor_base(kN, hdr['F']); F = len(fb)
primes_c = (ctypes.c_int32 * F)(*fb); logs = (ctypes.c_uint8 * F)()
lp_bound = hdr['LP']; slack = 1.5
thr_log2 = math.log2(M) + 0.5*math.log2(kN) - math.log2(lp_bound) - slack
scale = min(1.0, 118.0/thr_log2)
for i, p in enumerate(fb): logs[i] = max(1, int(round(math.log2(p)*scale)))
init = 128 - int(round(thr_log2*scale))
rnd = random.Random(5)
r1 = (ctypes.c_int32 * F)(*[rnd.randrange(p) if i > 0 else -1 for i, p in enumerate(fb)])
r2 = (ctypes.c_int32 * F)(*[rnd.randrange(p) if i > 0 else -1 for i, p in enumerate(fb)])
d_arr = (ctypes.c_int32 * F)(*[rnd.randrange(p) for p in fb])
L = 2*M; S = (ctypes.c_uint8 * L)(); cand = (ctypes.c_int32 * 4096)()
NP = 40
t1 = time.perf_counter()
for _ in range(NP): SQ.LIB.sieve_block(S, L, primes_c, logs, r1, r2, F, 1, M, init)
t_sieve = (time.perf_counter() - t1) / NP
t1 = time.perf_counter()
for _ in range(NP): nc = SQ.LIB.scan_block(S, L, cand, 4096)
t_scan = (time.perf_counter() - t1) / NP
t1 = time.perf_counter()
for _ in range(NP): SQ.LIB.update_roots(r1, r2, d_arr, primes_c, F, 1)
t_upd = (time.perf_counter() - t1) / NP
wall_per_poly = rows[-1]['t'] / rows[-1]['poly'] * 2   # 2 kernen → kern-tijd per polynoom
P(f"\n3. Tijd per polynoom (F={F}, 2M={L}; gemeten los, met de SIQS-run op nice 10 ernaast): C-zeef {1e3*t_sieve:.2f} ms, scan {1e3*t_scan:.2f} ms, wortelupdate {1e3*t_upd:.3f} ms, kandidaten/polynoom {nc}")
P(f"   kern-tijd per polynoom in de run: {1e3*wall_per_poly:.2f} ms → zeef+scan+update = {100*(t_sieve+t_scan+t_upd)/wall_per_poly:.0f} %, rest (Python: kandidaten delen, relaties, nieuwe a elke {1<<(hdr['s']-1)} polynomen) ≈ {100*(1-(t_sieve+t_scan+t_upd)/wall_per_poly):.0f} %")
P(f"   zeefsnelheid: {L/t_sieve/1e9:.2f}·10⁹ posities/s per kern (run: {rows[-1]['poly']*L/rows[-1]['t']/2/1e9:.2f}·10⁹ per kern alles inbegrepen)")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r20_06.txt', 'w').write('\n'.join(out) + '\n')
