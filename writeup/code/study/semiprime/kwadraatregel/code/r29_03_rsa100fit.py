"""Ronde 29, idee 3: RSA-100-run — alle meetpunten, waarom de kwadratische groei afvlakt, verzadigend verjaardagsmodel, nieuwe eindtijd, Gauss-schatting."""
import re, math, sys, time, os
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
from fractions import Fraction as Fr
from r14_common import los_op
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
rows = []; hdr = None; fin = None
for line in open('results/siqs_rsa100.txt'):
    m = re.match(r'N=(\d+) \((\d+) cijfers\) k=(\d+) F=(\d+) pmax=(\d+) M=(\d+) s=(\d+) LP<(\d+)', line)
    if m: hdr = dict(F=int(m[4]), pmax=int(m[5]), M=int(m[6]), LP=int(m[8]))
    m = re.match(r'\s*([\d.]+)s\s+rel (\d+)/(\d+)\s+\(vol (\d+), gecombineerd (\d+), partieel (\d+), polynomen (\d+)\)', line)
    if m: rows.append(dict(t=float(m[1]), rel=int(m[2]), need=int(m[3]), vol=int(m[4]), comb=int(m[5]), part=int(m[6]), poly=int(m[7])))
    m = re.match(r'\s*klaar: ([\d.]+) s \(zeef ([\d.]+), lin\.alg\. ([\d.]+)\)', line)
    if m: fin = (float(m[1]), float(m[2]), float(m[3]))
need = rows[-1]['need']; T = [r['t'] for r in rows]
P(f"# Ronde 29 idee 3: RSA-100-run doorgelicht met {len(rows)} meetpunten (laatste t = {T[-1]:.0f} s, rel {rows[-1]['rel']}/{need}){'; KLAAR' if fin else ''}")
P("t(s)     vol    comb   partieel  vol/t    part/t   comb/part²   vol/poly")
for r in rows:
    P(f"{r['t']:8.0f} {r['vol']:6d} {r['comb']:6d} {r['part']:8d}  {r['vol']/r['t']:.4f}  {r['part']/r['t']:.3f}  {r['comb']/r['part']**2:.3e}  {r['vol']/r['poly']:.3e}")
# 1. kwadratische fit op eerste 4, eerste 8, alle
def fitq(rs):
    A = [[Fr(r['t']), Fr(r['t'])**2] for r in rs]; y = [Fr(r['rel']) for r in rs]; return [float(v) for v in los_op(A, y)]
def eind_q(al, be): return (-al + math.sqrt(al*al + 4*be*need))/(2*be)
for k in (4, 8, len(rows)):
    al, be = fitq(rows[:k]); te = eind_q(al, be)
    err = max(abs((al*r['t']+be*r['t']**2)/r['rel'] - 1) for r in rows)
    P(f"1. kwadratische fit op eerste {k:2d} punten: rel = {al:.4f} t + {be:.3e} t² → zeefeinde {te:.0f} s = {te/3600:.2f} u; max. fout over alle punten {100*err:.1f} %")
# 2. waarom vlakt het af: comb/part² daalt van 9.3e-7 naar 1.0e-6 ... verzadiging? toets verjaardagsmodel met B bakken: comb = part - B(1 - exp(-part/B))
def comb_model(part, B): return part - B*(1 - math.exp(-part/B))
best = None
for lb in range(40, 80):
    B = 10**(lb/10)
    sse = sum((comb_model(r['part'], B) - r['comb'])**2 for r in rows)
    if best is None or sse < best[0]: best = (sse, B)
B = best[1]
# fijnslijpen
for _ in range(3):
    cands = [B*(1+d) for d in (-0.1,-0.05,-0.02,0,0.02,0.05,0.1)]
    B = min(cands, key=lambda b: sum((comb_model(r['part'], b) - r['comb'])**2 for r in rows))
P(f"\n2. Gecombineerde relaties: zuiver kwadratisch comb = c·part² met c = {rows[-1]['comb']/rows[-1]['part']**2:.3e} (laatste punt) tegen {rows[0]['comb']/rows[0]['part']**2:.3e} (eerste): de verhouding stijgt eerst (kleine grote priemen oververtegenwoordigd) en vlakt dan af.")
P(f"   Verjaardagsmodel met B effectieve bakken: comb = part − B(1 − e^(−part/B)); beste B = {B:.3e} (LP-grens {hdr['LP']:.1e}, aantal priemen in (pmax, LP) ≈ {hdr['LP']/math.log(hdr['LP']) - hdr['pmax']/math.log(hdr['pmax']):.2e})")
for r in rows: P(f"   t={r['t']:.0f}: comb echt {r['comb']}, model {comb_model(r['part'], B):.0f} ({100*(comb_model(r['part'], B)/r['comb']-1):+.1f} %), kwadratisch c·part² {1.0e-6*r['part']**2:.0f}")
# vol en part lineair? fit vol = a t + b (laatste 8 punten) en part = g t
n8 = rows[-8:]
def fitlin(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n; sxx = sum((x-mx)**2 for x in xs); sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys)); b = sxy/sxx; return b, my - b*mx
av, bv = fitlin([r['t'] for r in n8], [r['vol'] for r in n8]); ap, bp = fitlin([r['t'] for r in n8], [r['part'] for r in n8])
P(f"   vol = {av:.4f} t + {bv:.0f} (laatste 8 punten), partieel = {ap:.3f} t + {bp:.0f}; vol/t over de run: {rows[0]['vol']/rows[0]['t']:.4f} → {rows[-1]['vol']/rows[-1]['t']:.4f} (+{100*(rows[-1]['vol']/rows[-1]['t']/(rows[0]['vol']/rows[0]['t'])-1):.0f} %: de eerste 4830 s bevatten de opstart en 1 kern Python-overhead)")
def tot_model(t): return av*t + bv + comb_model(ap*t + bp, B)
lo, hi = T[-1], 2e5
while hi - lo > 1:
    mid = (lo+hi)/2
    if tot_model(mid) < need: lo = mid
    else: hi = mid
t_sat = lo
alq, beq = fitq(rows); t_q = eind_q(alq, beq)
start = 19 + 7/60
def utc(tt): u = (start + tt/3600) % 24; return f"{int(u):02d}:{int((u%1)*60):02d}"
P(f"\n3. Eindtijd zeef: verzadigend model {t_sat:.0f} s = {t_sat/3600:.2f} u ({utc(t_sat)} UTC); kwadratisch alle punten {t_q:.0f} s = {t_q/3600:.2f} u ({utc(t_q)} UTC); ronde 20/21 voorspelde 41 700 s (06:41 UTC) uit 4 punten — de run loopt {100*(t_sat/41700-1):.0f} % achter op die voorspelling")
P(f"   model-check: bij t = {T[-1]:.0f} geeft het verzadigende model {tot_model(T[-1]):.0f} relaties tegen echt {rows[-1]['rel']}")
# 4. Gauss-tijd met de oude dichte Python-eliminatie van siqs.py: 84 cijfers 13 024 x 13 001 in 132,9 s; schaal n^2.7 (21.4) en n^3
n84 = 13024; t84 = 132.9
for ex in (2.7, 3.0):
    P(f"4. Gauss (dichte Python, siqs.py): {t84:.0f} s × ({need}/{n84})^{ex} = {t84*(need/n84)**ex:.0f} s = {t84*(need/n84)**ex/60:.0f} min")
P(f"   totaal verwacht: zeef {t_sat/3600:.1f} u + Gauss {t84*(need/n84)**2.7/60:.0f}–{t84*(need/n84)**3/60:.0f} min → klaar ≈ {utc(t_sat + t84*(need/n84)**2.85)} UTC; controle daarna met code/r20_06_check.py (leest N en factor uit het log)")
if fin: P(f"   ECHT: totaal {fin[0]:.0f} s, zeef {fin[1]:.0f} s = {fin[1]/3600:.2f} u, lin.alg. {fin[2]:.0f} s")
P(f"\n5. Zeefposities tot nu: {rows[-1]['poly']*2*hdr['M']:.2e} ({rows[-1]['poly']*2*hdr['M']/rows[-1]['t']/1e9:.2f}·10⁹ /s op 2 kernen); geprojecteerd totaal {tot_model(t_sat) and (rows[-1]['poly']/rows[-1]['t'])*t_sat*2*hdr['M']:.2e} = 10^{math.log10((rows[-1]['poly']/rows[-1]['t'])*t_sat*2*hdr['M']):.2f}")
P(f"\nrekentijd {time.time()-t0:.2f} s")
open('results/r29_03.txt', 'w').write('\n'.join(out) + '\n')
