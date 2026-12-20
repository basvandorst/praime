"""Ronde 29, idee 4: fasediagram v3 met bit-parallelle hyperbool (0,16 ns/stap, 28.5), rho 12,7/55,5 ns, C-ECM (exponent 1, 22.6) en Python-ECM x20 boven 2^126 (26.4),
SIQS gemeten (30-38: 22.6; 48-84: v1 siqs_schaal). Haarlijn-aandeel per cijferlengte uit de half-discrete θ-verdeling (18.10): aandeel semipriemen met θ ≤ θ*(m).
Oude versie bewaard als results/beelden/14_fasediagram_v2.png."""
import sys, os, math, json, shutil, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
from r19_common import Img
L = math.log; t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
pr("# Ronde 29 idee 4: fasediagram met bit-parallelle hyperbool (28.5) — grenzen, haarlijn-aandeel per cijferlengte, beeld 14 hertekend (oude versie 14_fasediagram_v2.png)")
HYP_NEW = 0.16e-9; HYP_OLD64 = 1.05e-9; HYP_OLD128 = 1.5e-9
RHO64 = 12.7e-9; RHO128 = 55.5e-9
def t_ecm(p, bits):
    if p <= 1e6: return 2e-4
    t = math.exp(-19.862 + math.sqrt(2*L(p)*L(L(p))))
    return t * (20 if bits >= 126 else 1)          # Python-ECM 20x duurder (26.4) boven 2^126
siqs_pts = [(30, 0.023), (34, 0.043), (38, 0.093), (48, 0.42), (54, 1.35), (60, 4.85), (66, 16.7), (72, 73.7), (78, 338), (84, 1443)]
def Lm(d): lm = d*L(10); return math.sqrt(lm*L(lm))
xs = [Lm(d) for d, t in siqs_pts if d >= 48]; ys = [L(t) for d, t in siqs_pts if d >= 48]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n; sb = sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs); sa = my - sb*mx
def t_siqs(m):
    d = math.log10(m)
    if d >= 48: return math.exp(sa + sb*Lm(d))
    if d <= 30: return 0.023
    for (d1, t1), (d2, t2) in zip(siqs_pts, siqs_pts[1:]):
        if d1 <= d <= d2: return math.exp(L(t1) + (d-d1)/(d2-d1)*(L(t2)-L(t1)))
def tijden(m, th, hyp_ns=None):
    sm = math.sqrt(m); p = sm*math.exp(-th); bits = math.log2(m)
    d = sm*(math.cosh(th) - 1) + 1
    hyp = d * (hyp_ns if hyp_ns else HYP_NEW)
    rho = 1.14*math.sqrt(p)*(RHO64 if bits < 63 else RHO128) * 2.0
    proef = (p/L(p) if p > 10 else 1) * 1.9e-9
    hart = 1.3*m**(1/3) * 23e-9
    return {'hyperbool': hyp, 'rho': rho, 'proefdeling': proef, 'Hart': hart, 'ECM': t_ecm(p, bits), 'SIQS': t_siqs(m)}
KLEUR = {'hyperbool': (230,180,40), 'rho': (140,80,200), 'proefdeling': (60,120,220), 'Hart': (70,170,90), 'ECM': (220,90,70), 'SIQS': (120,120,120)}
pr(f"SIQS-fit 48–84 (v1): ln t = {sa:.3f} + {sb:.3f}√(ln m ln ln m); ECM: ln t = −19,862 + √(2 ln p ln ln p) (C), ×20 boven 2^126 (Python); rho 1,14√p × 2 × 12,7/55,5 ns; hyperbool 0,16 ns/stap (oud 1,05/1,5)")
pr("\n[grenzen in θ per cijferlengte; eerste kolom: θ* waar de hyperbool ophoudt de goedkoopste te zijn (nieuw / oud)]")
def theta_star(m, hyp_ns):
    thmax = 0.5*L(m/9); lo, hi = 0.0, thmax
    T0 = tijden(m, 0.0, hyp_ns)
    if min(T0, key=T0.get) != 'hyperbool': return 0.0
    for _ in range(60):
        mid = (lo+hi)/2; T = tijden(m, mid, hyp_ns)
        if min(T, key=T.get) == 'hyperbool': lo = mid
        else: hi = mid
    return lo
# haarlijn-aandeel: aandeel oneven semipriemen ~ m met θ ≤ θ*  (p ≥ √m e^{−θ*}); dichtheid van ln p over semipriemen ∝ 1/(u (ln m − u)) (28.1), p van 3 tot √m
def aandeel(m, thstar):
    lm = L(m); u_lo = L(3); u_hi = 0.5*lm; u_c = 0.5*lm - thstar
    def F(a, b, n=4000):
        s = 0.0; h = (b-a)/n
        for i in range(n):
            u = a + (i+0.5)*h; s += 1.0/(u*(lm-u))
        return s*h
    return F(max(u_c, u_lo), u_hi) / F(u_lo, u_hi) if u_c < u_hi else 0.0
rows = []
for dig in (10, 12, 15, 18, 20, 25, 30, 40, 50, 60, 80, 100, 130):
    m = 10.0**dig; bits = math.log2(m); old = HYP_OLD64 if bits < 63 else HYP_OLD128
    tn = theta_star(m, HYP_NEW); to = theta_star(m, old)
    rn = math.exp(2*tn) - 1; ro = math.exp(2*to) - 1
    an = aandeel(m, tn); ao = aandeel(m, to)
    thmax = 0.5*L(m/9); prev = None; segs = []
    for i in range(1201):
        th = thmax*i/1200; T = tijden(m, th); w = min(T, key=T.get)
        if w != prev: segs.append((th, w)); prev = w
    rows.append((dig, tn, rn, an, to, ro, ao))
    pr(f"  {dig:>3} cijfers: θ* {tn:.4f} / {to:.4f}  (r* − 1 = {rn:.4f} / {ro:.4f}, verhouding {rn/ro if ro>0 else float('nan'):.2f});  haarlijn-aandeel {100*an:.2f} % / {100*ao:.2f} %;  banden: " + '  '.join(f"θ≥{th:.2f}:{w}" for th, w in segs))
pr("  (r*-waarden ter vergelijking: 28.5 gaf r* − 1 = 0,77 / 0,36 / 0,21 / 0,14 / 0,12 / 0,0054 bij 10^12/14/16/18/20/30 met gemeten rho-tijden; hier modelmatig met 1,14√p × 2 iteraties)")
# aandeel-wet: aandeel ∝ θ* ∝ sqrt(d*/√m): fit aandeel = c·m^-γ
import statistics
xs_ = [d*L(10) for d, tn, rn, an, to, ro, ao in rows if 12 <= d <= 60 and an > 0]; ys_ = [L(an) for d, tn, rn, an, to, ro, ao in rows if 12 <= d <= 60 and an > 0]
if len(xs_) > 2:
    n = len(xs_); mx = sum(xs_)/n; my = sum(ys_)/n; g = -sum((x-mx)*(y-my) for x, y in zip(xs_, ys_))/sum((x-mx)**2 for x in xs_)
    pr(f"  haarlijn-aandeel (nieuw) ∝ m^(−{g:.3f}) over 12–60 cijfers (theorie: θ* ∝ √(d*/√m), d* ∝ √p·… → exponent ≈ 1/8 bij vaste rho/hyperbool-verhouding; de 128-bit-sprong bij 2^63 en ECM boven ~30 cijfers verstoren de zuivere wet)")
# beeld
if os.path.exists('results/beelden/14_fasediagram.png') and not os.path.exists('results/beelden/14_fasediagram_v2.png'):
    shutil.copy('results/beelden/14_fasediagram.png', 'results/beelden/14_fasediagram_v2.png')
W, H = 1300, 700; X0, X1 = 1, 130; mL, mR, mT, mB = 60, 20, 20, 50
img = Img(W, H)
def px(x): return mL + (x - X0)/(X1 - X0)*(W - mL - mR)
THMAX = 0.5*L(10.0**X1/9)
def py(th): return H - mB - th/THMAX*(H - mT - mB)
iso = (1, 3600, 86400, 365*86400)
for i in range(mL, W - mR):
    x = X0 + (i - mL)/(W - mL - mR)*(X1 - X0); m = 10.0**x; thm = 0.5*L(m/9)
    for j in range(mT, H - mB):
        th = (H - mB - j)/(H - mT - mB)*THMAX
        if th > thm: continue
        T = tijden(m, th); w = min(T, key=T.get); img.put(i, j, KLEUR[w]); tb = T[w]
        for lvl in iso:
            if abs(L(tb) - L(lvl)) < 0.04: img.put(i, j, (0,0,0))
# haarlijn apart zichtbaar: onderste rij pixels per kolom in hyperboolkleur verdikken (θ* is te klein voor 1 pixel) -> markeer met een 3 px gele band waar θ*>0
for i in range(mL, W - mR):
    x = X0 + (i - mL)/(W - mL - mR)*(X1 - X0); m = 10.0**x
    if theta_star(m, HYP_NEW) > 0:
        for j in range(H - mB - 3, H - mB): img.put(i, j, KLEUR['hyperbool'])
for i in range(mL, W - mR): img.put(i, H - mB, (0,0,0))
for j in range(mT, H - mB): img.put(mL, j, (0,0,0))
for x in range(10, 131, 10):
    i = int(px(x)); img.rect(i, H - mB, i+1, H - mB + 6, (0,0,0)); img.text(i - 6, H - mB + 10, str(x), (0,0,0), 2)
for th in range(0, int(THMAX)+1, 10):
    j = int(py(th)); img.rect(mL - 6, j, mL, j+1, (0,0,0)); img.text(10, j - 4, str(th), (0,0,0), 2)
rsa = json.load(open('results/rsa_punten.json'))
for r in rsa:
    th = 0.5*L(1 + r['r1']); x = r['cijfers']
    if x <= X1: img.ring(px(x), py(th), 6, 2, (0,0,0)); img.disc(px(x), py(th), 3, (255,255,255))
for m, p, q in ((15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)):
    th = 0.5*L(q/p); img.ring(px(math.log10(m)), py(th), 5, 2, (0,0,0))
y = mT + 10; x = W - 300
for nn, (k, c) in enumerate(KLEUR.items(), 1):
    img.rect(x, y, x+18, y+12, c); img.text(x + 26, y + 1, str(nn), (0,0,0), 2); y += 20
img.save('results/beelden/14_fasediagram.png')
pr("\nBeeld results/beelden/14_fasediagram.png hertekend (v3): legenda 1 hyperbool, 2 rho, 3 proefdeling, 4 Hart, 5 ECM, 6 SIQS; gele onderrand = kolommen waar de haarlijn bestaat (θ* > 0, te dun voor een pixel); zwarte lijnen iso-tijd 1 s / 1 u / 1 dag / 1 jaar; ringen RSA-getallen en puzzelrijen.")
# aandeel per cijferlengte voor alle semipriemen (niet alleen gebalanceerd): wat wint waar
pr("\n[aandeel van alle semipriemen per winnaar, half-discrete θ-verdeling, per cijferlengte]")
for dig in (15, 20, 30, 40, 60, 100):
    m = 10.0**dig; lm = L(m); cnt = {}; tot = 0.0
    for i in range(2000):
        u = L(3) + (0.5*lm - L(3))*(i+0.5)/2000; wgt = 1.0/(u*(lm-u)); th = 0.5*lm - u
        T = tijden(m, th); w = min(T, key=T.get); cnt[w] = cnt.get(w, 0) + wgt; tot += wgt
    pr(f"  {dig:>3} cijfers: " + ', '.join(f"{k} {100*v/tot:.1f} %" for k, v in sorted(cnt.items(), key=lambda kv: -kv[1])))
pr(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r29_04.txt', 'w').write('\n'.join(out) + '\n')
