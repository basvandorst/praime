"""Ronde 19, idee 6: de RSA-100-run doorgelicht (results/siqs_rsa100.txt, ijking results/siqs_lang.txt 84 cijfers)."""
import re, math, sys
from fractions import Fraction as Fr
sys.path.insert(0, 'code')
from r14_common import los_op

def lees(pad):
    hdr = None; rows = []
    for line in open(pad):
        m = re.match(r'N=(\d+) \((\d+) cijfers\) k=(\d+) F=(\d+) pmax=(\d+) M=(\d+) s=(\d+) LP<(\d+)', line)
        if m: hdr = dict(N=int(m[1]), cijfers=int(m[2]), k=int(m[3]), F=int(m[4]), pmax=int(m[5]), M=int(m[6]), s=int(m[7]), LP=int(m[8])); continue
        m = re.match(r'\s*([\d.]+)s\s+rel (\d+)/(\d+)\s+\(vol (\d+), gecombineerd (\d+), partieel (\d+), polynomen (\d+)\)', line)
        if m: rows.append(dict(t=float(m[1]), rel=int(m[2]), need=int(m[3]), vol=int(m[4]), comb=int(m[5]), part=int(m[6]), poly=int(m[7])))
    return hdr, rows

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

hdr, rows = lees('results/siqs_rsa100.txt')
hdr84, rows84 = lees('results/siqs_lang.txt')
# alleen de 84-cijfer-run (laatste header in siqs_lang)
P(f"RSA-100 run: F={hdr['F']} M={hdr['M']} s={hdr['s']} LP<{hdr['LP']}  meetpunten {len(rows)}")
need = rows[-1]['need']
for r in rows:
    P(f"  t={r['t']:8.1f}s rel={r['rel']:6d} vol={r['vol']:5d} comb={r['comb']:5d} part={r['part']:6d} poly={r['poly']:9d}  "
      f"vol/t={r['vol']/r['t']:.4f}/s  comb/part²={r['comb']/r['part']**2:.3e}  poly/s={r['poly']/r['t']:.0f}")

# 1. lineair model voor volle relaties: vol = a*t ; kwadratisch voor gecombineerde: comb = c*part², part = g*t
ts = [r['t'] for r in rows]
a_vol = sum(r['vol']*r['t'] for r in rows)/sum(r['t']**2 for r in rows)
g_part = sum(r['part']*r['t'] for r in rows)/sum(r['t']**2 for r in rows)
c_comb = sum(r['comb']*r['part']**2 for r in rows)/sum(r['part']**4 for r in rows)
P(f"\nModel: vol ≈ {a_vol:.5f}·t, part ≈ {g_part:.4f}·t, comb ≈ {c_comb:.4e}·part²  (verjaardagsmodel: comb ≈ part²/(2·#grote priemen))")
# effectief aantal 'grote priemen' bakken
P(f"  effectief aantal grote-priem-bakken 1/(2c) = {1/(2*c_comb):.3e}; priemen tussen pmax={hdr['pmax']} en LP={hdr['LP']}: ≈ {hdr['LP']/math.log(hdr['LP'])-hdr['pmax']/math.log(hdr['pmax']):.3e}")
# fit rel = alpha t + beta t^2 (kleinste kwadraten door oorsprong)
A = [[Fr(r['t']), Fr(r['t'])**2] for r in rows]; y = [Fr(r['rel']) for r in rows]
alpha, beta = [float(v) for v in los_op(A, y)]
P(f"  fit rel = {alpha:.5f}·t + {beta:.3e}·t²")
for r in rows:
    P(f"    t={r['t']:.0f}: model {alpha*r['t']+beta*r['t']**2:.0f} vs echt {r['rel']}")
# los op alpha t + beta t^2 = need
disc = alpha**2 + 4*beta*need
t_fin = (-alpha + math.sqrt(disc))/(2*beta)
t_lin = need/(rows[-1]['rel']/rows[-1]['t'])
# model 2: vol lineair + comb kwadratisch
def rel_model2(t): return a_vol*t + c_comb*(g_part*t)**2
lo, hi = rows[-1]['t'], 1e7
while hi-lo > 1:
    mid = (lo+hi)/2
    if rel_model2(mid) < need: lo = mid
    else: hi = mid
t_fin2 = lo
P(f"\nVoorspelde zeef-eindtijd (need={need}): kwadratische fit {t_fin:.0f} s = {t_fin/3600:.2f} u; vol+comb-model {t_fin2:.0f} s = {t_fin2/3600:.2f} u; "
  f"lineair op huidige snelheid {t_lin:.0f} s = {t_lin/3600:.2f} u")
P(f"  gestart 19:07 UTC → zeef klaar rond {19+7/60+t_fin/3600:.2f} u UTC (kwadratisch) resp. {19+7/60+t_fin2/3600:.2f} u UTC (vol+comb)  (dag-overgang: trek 24 af)")
P(f"  aandeel gecombineerd bij einde (model 2): {c_comb*(g_part*t_fin2)**2/need:.2f}")

# 2. ijking op de 84-cijfer-run: zelfde fit
A84 = [[Fr(r['t']), Fr(r['t'])**2] for r in rows84]; y84 = [Fr(r['rel']) for r in rows84]
al84, be84 = [float(v) for v in los_op(A84, y84)]
# voorspel vanaf de eerste 3 punten van 84
A3 = [[Fr(r['t']), Fr(r['t'])**2] for r in rows84[:3]]; y3 = [Fr(r['rel']) for r in rows84[:3]]
al3, be3 = [float(v) for v in los_op(A3, y3)]
need84 = rows84[-1]['need']
t84 = (-al3 + math.sqrt(al3**2 + 4*be3*need84))/(2*be3)
P(f"\nIJking 84 cijfers: volledige fit rel = {al84:.4f}·t + {be84:.3e}·t²; fit op eerste 3 punten voorspelt zeefeinde {t84:.0f} s, echt 1310 s (fout {100*(t84/1310-1):+.0f} %)")
# ratio comb/part^2 bij 84
r84 = rows84[-1]
P(f"  84: comb/part² eind = {r84['comb']/r84['part']**2:.3e}; eerste punt {rows84[0]['comb']/rows84[0]['part']**2:.3e} (RSA-100 nu {rows[-1]['comb']/rows[-1]['part']**2:.3e})")

# 3. kosten in zeefposities
pos_per_poly = 2*hdr['M']
pos = rows[-1]['poly']*pos_per_poly
P(f"\nZeefposities: 2M = {pos_per_poly} per polynoom; tot nu {rows[-1]['poly']} polynomen = {pos:.3e} posities in {rows[-1]['t']:.0f} s = {pos/rows[-1]['t']:.3e} posities/s (2 kernen)")
P(f"  posities per relatie tot nu: {pos/rows[-1]['rel']:.3e}; per volle relatie {pos/rows[-1]['vol']:.3e}; relaties per polynoom {rows[-1]['rel']/rows[-1]['poly']:.5f}")
poly_fin = rows[-1]['poly']/rows[-1]['t']*t_fin2
P(f"  verwacht totaal: {poly_fin:.3e} polynomen, {poly_fin*pos_per_poly:.3e} zeefposities ≈ 10^{math.log10(poly_fin*pos_per_poly):.1f}")
pos84 = r84['poly']*2*hdr84['M']
P(f"  84 cijfers: {pos84:.3e} posities voor {r84['rel']} relaties ({pos84/r84['rel']:.3e} per relatie); verhouding 100/84 per relatie: {(pos/rows[-1]['rel'])/(pos84/r84['rel']):.1f}")
# L_N[1/2,c] check
def L(N, c): ln = math.log(N); return math.exp(c*math.sqrt(ln*math.log(ln)))
N100 = hdr['N']; N84 = hdr84['N']
c_pos = math.log((poly_fin*pos_per_poly)/pos84)/ (math.sqrt(math.log(N100)*math.log(math.log(N100))) - math.sqrt(math.log(N84)*math.log(math.log(N84))))
c_t = math.log(t_fin2/1310)/ (math.sqrt(math.log(N100)*math.log(math.log(N100))) - math.sqrt(math.log(N84)*math.log(math.log(N84))))
P(f"  L_N[1/2,c]-exponent uit 84→100: posities c = {c_pos:.3f}, zeeftijd c = {c_t:.3f} (theorie 1; eerdere fit 0,90–1,04)")

# 4. algebra-tijd: Gauss met Python-ints ~ n^3/woord
n84 = hdr84['F']; n100 = hdr['F']
for exp in (2, 3):
    P(f"  lin.alg. schaal n^{exp}: 132,9 s × ({n100}/{n84})^{exp} = {132.9*(n100/n84)**exp:.0f} s = {132.9*(n100/n84)**exp/60:.0f} min")
P(f"  totaal verwacht: zeef {t_fin2/3600:.1f} u + algebra {132.9*(n100/n84)**3/3600:.1f} u (n³) ≈ {(t_fin2+132.9*(n100/n84)**3)/3600:.1f} u; de 7–15 u-schatting: {'op koers' if t_fin2/3600 < 15 else 'NIET op koers (langzamer)'}")

# 5. vergelijking met puzzelfamilie in stappen
sqrtN = math.isqrt(N100)
P(f"\nVergelijking in stappen voor RSA-100 (N ≈ 10^{math.log10(N100):.1f}):")
P(f"  hyperbool (Fermat) d ≈ 10^46,2 (ronde 16); Lehman/Hart N^(1/3) = 10^{math.log10(N100)/3:.1f}; rho √p = 10^{math.log10(N100)/4:.1f}; proefdeling 10^{math.log10(N100)/2:.1f}")
P(f"  SIQS hier: 10^{math.log10(poly_fin*pos_per_poly):.1f} zeefposities (≈ 10^{math.log10(poly_fin*pos_per_poly*0.3):.1f} machinestappen bij ~0,3 bewerking/positie) in ≈ 10^{math.log10(t_fin2):.1f} s")
P(f"  verhouding hyperbool/SIQS: 10^{46.2-math.log10(poly_fin*pos_per_poly):.1f}; rho/SIQS: 10^{math.log10(N100)/4-math.log10(poly_fin*pos_per_poly):.1f}")
open('results/r19_06.txt', 'w').write('\n'.join(out) + '\n')
