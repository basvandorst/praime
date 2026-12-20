"""Ronde 20, idee 5: fasediagram van de goedkoopste methode over (log10 m, theta), m = p q, theta = 1/2 ln(q/p).
Tijdmodellen (seconden op deze machine, gemeten stapkosten r19_05 / r20_04, SIQS-fit uit results/siqs_schaal.txt):
 hyperbool: stappen d = a - ceil(sqrt m) ~ sqrt(m)(cosh theta - 1), 0,85 ns (64-bit) / 2,5 ns (128-bit, geschat 3x)
 rho: 4 sqrt(p) iteraties, 10,5 ns (m < 2^63) / 41 ns (groter)
 proefdeling: pi(p) ~ p/ln p delingen, 1,9 ns
 Hart/Lehman: 1,3 m^(1/3) stappen, 23 ns
 ECM: fit log t = alfa + beta sqrt(2 ln p ln ln p) op de metingen van idee 4 (p = 1e9..1e15)
 SIQS: fit log t = alfa + beta sqrt(ln m ln ln m) op 48..84 cijfers (siqs_schaal) + RSA-100-voorspelling 12 u
Beeld: results/beelden/14_fasediagram.png; x = log10 m (1..130), y = theta; markeringen: 26 RSA-getallen, 7 puzzelrijen; iso-tijdlijnen 1 s, 1 u, 1 jaar."""
import sys, math, time, json
sys.path.insert(0, 'code')
from r19_common import Img, corr
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
L = math.log
def fit_lin(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    b = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs); return my - b*mx, b
# ECM-fit (idee 4, gemiddelde seconden per getal)
ecm_meet = [(1e9, 5.64e-4), (1e10, 6.02e-4), (1e11, 1.88e-3), (1e13, 6.77e-3), (1e15, 2.09e-2)]
ea, eb = fit_lin([math.sqrt(2*L(p)*L(L(p))) for p, t in ecm_meet], [L(t) for p, t in ecm_meet])
def t_ecm(p): return math.exp(ea + eb*math.sqrt(2*L(p)*L(L(p)))) if p > 1e6 else 2e-4
# SIQS-fit: cijfers -> seconden (siqs_schaal: 48 0,42; 54 1,35; 60 4,85; 66 16,7; 72 73,7; 78 338; 84 1443; 100: 12 u voorspeld r19_06)
siqs_meet = [(48, 0.42), (54, 1.35), (60, 4.85), (66, 16.7), (72, 73.7), (78, 338), (84, 1443), (100, 12*3600)]
def Lm(d): lm = d*L(10); return math.sqrt(lm*L(lm))
sa, sb = fit_lin([Lm(d) for d, t in siqs_meet], [L(t) for d, t in siqs_meet])
def t_siqs(m): return max(0.03, math.exp(sa + sb*Lm(math.log10(m))))   # vloer 0,03 s: Python-overhead van de eigen SIQS (gemeten 30 cijfers 0,04 s, 36: 0,06 s)
pr("# Ronde 20 idee 5: fasediagram goedkoopste methode over (log10 m, theta)")
pr(f"ECM-fit: ln t = {ea:.3f} + {eb:.3f} sqrt(2 ln p ln ln p)  (beta = 1 zou L_p[1/2, sqrt2] zijn; gemeten beta {eb:.2f})")
pr(f"SIQS-fit: ln t = {sa:.3f} + {sb:.3f} sqrt(ln m ln ln m)  (c = {sb:.3f}, theorie 1); vloer 0,03 s")
pr("Voorbehoud: de ECM-fit komt uit p = 1e9..1e15 en extrapoleert optimistisch (beta 0,87 < 1, geen polynoomfactor); de ECM/SIQS-grens bij theta ~ 15 (p ~ 1e-6.5 * sqrt m) is daardoor bij > 60 cijfers te laag ingeschat; de ladder hyperbool -> rho -> ECM -> SIQS/proefdeling zelf is robuust.")
def tijden(m, th):
    """dict methode -> seconden voor m = pq, theta."""
    sm = math.sqrt(m); p = sm*math.exp(-th); q = sm*math.exp(th)
    d = sm*(math.cosh(th) - 1) + 1
    bits = math.log2(m)
    hyp = d * (0.85e-9 if bits < 63 else 2.5e-9)
    rho = 4*math.sqrt(p) * (10.5e-9 if bits < 63 else 41e-9)
    proef = (p/L(p) if p > 10 else 1) * 1.9e-9
    hart = 1.3*m**(1/3) * 23e-9
    ecm = t_ecm(p) * (1 if bits < 126 else 4)        # bignum-straf boven 2^126 (geschat)
    siqs = t_siqs(m)
    return {'hyperbool': hyp, 'rho': rho, 'proefdeling': proef, 'Hart': hart, 'ECM': ecm, 'SIQS': siqs}
KLEUR = {'hyperbool': (230,180,40), 'rho': (140,80,200), 'proefdeling': (60,120,220), 'Hart': (70,170,90), 'ECM': (220,90,70), 'SIQS': (120,120,120)}
# tabel: grenzen in theta per cijferlengte
pr("\nPer cijferlengte van m: goedkoopste methode langs theta (0 = gebalanceerd .. theta_max = 1/2 ln(m/9), p = 3), met tijd van de winnaar; grenzen = eerste theta waar de winnaar wisselt")
for dig in (10, 15, 20, 25, 30, 40, 50, 60, 80, 100, 130):
    m = 10.0**dig; thmax = 0.5*L(m/9); prev = None; segs = []; nst = 2000
    for i in range(nst+1):
        th = thmax*i/nst; T = tijden(m, th); w = min(T, key=T.get)
        if w != prev: segs.append((th, w, T[w])); prev = w
    beste0 = tijden(m, 0); w0 = min(beste0, key=beste0.get)
    pr(f"  {dig:>3} cijfers (theta_max {thmax:5.2f}): " + '  '.join(f"theta>={th:5.2f}: {w} ({t:.2e} s)" for th, w, t in segs))
# aandeel per methode (uniform in theta) en met de half-discrete massa (ronde 18.10: massa bij kleine p -> grote theta)
pr("\nAandeel van het theta-bereik per methode (uniform in theta):")
for dig in (15, 20, 30, 40, 60, 100):
    m = 10.0**dig; thmax = 0.5*L(m/9); cnt = {}
    for i in range(1000):
        th = thmax*(i+0.5)/1000; T = tijden(m, th); w = min(T, key=T.get); cnt[w] = cnt.get(w, 0) + 1
    pr(f"  {dig:>3} cijfers: " + ', '.join(f"{k} {v/10:.1f} %" for k, v in sorted(cnt.items(), key=lambda kv: -kv[1])))
# beeld
W, H = 1300, 700; X0, X1 = 1, 130; mL, mR, mT, mB = 60, 20, 20, 50
img = Img(W, H)
def px(x): return mL + (x - X0)/(X1 - X0)*(W - mL - mR)
THMAX = 0.5*L(10.0**X1/9)
def py(th): return H - mB - th/THMAX*(H - mT - mB)
iso = {1: [], 3600: [], 86400: [], 365*86400: []}
for i in range(mL, W - mR):
    x = X0 + (i - mL)/(W - mL - mR)*(X1 - X0); m = 10.0**x; thm = 0.5*L(m/9)
    for j in range(mT, H - mB):
        th = (H - mB - j)/(H - mT - mB)*THMAX
        if th > thm: continue
        T = tijden(m, th); w = min(T, key=T.get); img.put(i, j, KLEUR[w])
        tb = T[w]
        for lvl in iso:
            if abs(L(tb) - L(lvl)) < 0.04: img.put(i, j, (0,0,0))
# assen
for i in range(mL, W - mR): img.put(i, H - mB, (0,0,0))
for j in range(mT, H - mB): img.put(mL, j, (0,0,0))
for x in range(10, 131, 10):
    i = int(px(x)); img.rect(i, H - mB, i+1, H - mB + 6, (0,0,0)); img.text(i - 6, H - mB + 10, str(x), (0,0,0), 2)
for th in range(0, int(THMAX)+1, 10):
    j = int(py(th)); img.rect(mL - 6, j, mL, j+1, (0,0,0)); img.text(10, j - 4, str(th), (0,0,0), 2)

# RSA-getallen
rsa = json.load(open('results/rsa_punten.json'))
for r in rsa:
    th = 0.5*L(1 + r['r1']); x = r['cijfers']
    if x <= X1: img.ring(px(x), py(th), 6, 2, (0,0,0)); img.disc(px(x), py(th), 3, (255,255,255))
# puzzelrijen
for m, p, q in ((15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)):
    th = 0.5*L(q/p); img.ring(px(math.log10(m)), py(th), 5, 2, (0,0,0))
# legenda
y = mT + 10; x = W - 300
for n, (k, c) in enumerate(KLEUR.items(), 1):   # de pixelfont kent alleen cijfers: legenda 1..6, uitleg in results/r20_05.txt
    img.rect(x, y, x+18, y+12, c); img.text(x + 26, y + 1, str(n), (0,0,0), 2); y += 20
img.save('results/beelden/14_fasediagram.png')
pr("Legenda (de pixelfont kent alleen cijfers): " + ', '.join(f"{n} = {k}" for n, k in enumerate(KLEUR, 1)))
pr("\nBeeld results/beelden/14_fasediagram.png: x = log10 m (1..130), y = theta (0..theta_max(130 cijfers)); kleur = goedkoopste methode; zwarte lijnen = iso-tijd van de winnaar (1 s, 1 u, 1 dag, 1 jaar); ringen = RSA-getallen <= 130 cijfers en de 7 puzzelrijen")
# RSA-tabel: beste methode en tijd
pr("\nRSA-getallen (<= 130 cijfers) in het diagram: goedkoopste methode en modeltijd")
for r in rsa:
    if r['cijfers'] <= 130:
        m = 10.0**r['cijfers']; th = 0.5*L(1 + r['r1']); T = tijden(m, th); w = min(T, key=T.get)
        pr(f"  {r['naam']:<8} theta={th:.4f}  {w}: {T[w]:.2e} s = {T[w]/86400/365:.2e} jaar   (hyperbool {T['hyperbool']:.1e} s, rho {T['rho']:.1e}, ECM {T['ECM']:.1e}, SIQS {T['SIQS']:.1e})")
pr("Puzzelrijen: alle methoden in het microsecondengebied; het diagram geeft hier proefdeling/hyperbool volgens de kaart van ronde 19.4.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r20_05.txt', 'w').write('\n'.join(out) + '\n')
