"""Ronde 22, idee 6: kaart 30–38 cijfers gemeten — rho en ECM (C, code/r22_06_kaart3038.c) en de eigen SIQS (code/siqs.py) voor N van 30, 34, 38 cijfers;
grenzen rho/ECM/SIQS tegen de fit van het fasediagram (ronde 20.5); herfit en herteken beeld 14 (oude versie bewaard als 14_fasediagram_v1.png)."""
import sys, os, math, time, json, random, subprocess, shutil
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
from r19_common import Img
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
L = math.log
pr("# Ronde 22 idee 6: kaart 30–38 cijfers gemeten (rho, ECM in C 128 bit; SIQS in Python/C) tegen het modelfasediagram van ronde 20.5")
# ---- 1. C-metingen ----
if not os.path.exists('code/r22_06_kaart3038'):
    subprocess.run(['gcc', '-O2', '-o', 'code/r22_06_kaart3038', 'code/r22_06_kaart3038.c', '-lm'], check=True)
tc = time.time(); cout = subprocess.run(['./code/r22_06_kaart3038'], capture_output=True, text=True).stdout; tc = time.time() - tc
pr(f"\n[C-metingen, {tc:.1f} s]"); 
rows = []
for line in cout.splitlines():
    pr(line)
    parts = line.split()
    if parts and parts[0] in ('30', '34', '38') and '|' in line:
        d = int(parts[0]); lp = float(parts[1]); th = float(parts[2])
        seg = line.split('|')
        r = seg[1].split(); e = seg[2].split()
        rho_it = float(r[0]); rho_s = float(r[1]); ext = '(ext)' in seg[1]; ns = float(r[-1])
        B1 = int(e[0]); curves = float(e[1]); ecm_s = float(e[2])
        rows.append(dict(d=d, lp=lp, th=th, rho_it=rho_it, rho_s=rho_s, ext=ext, ns=ns, B1=B1, curves=curves, ecm_s=ecm_s))
# ---- 2. SIQS 30/34/38 ----
SIQS_GEMETEN = {30: [0.027+0.005, 0.017+0.005, 0.018+0.005], 34: [0.026+0.005, 0.038+0.005, 0.048+0.005], 38: [0.069+0.005, 0.088+0.005, 0.088+0.005]}  # zeef+lin.alg (+5 ms opstart), zaden 11,12,13, gemeten 7 dec 2026 02:0x UTC
if '--siqs' in sys.argv:
    import siqs as S
    pr("\n[SIQS, eigen implementatie, 2 processen, gebalanceerde p ≈ q; 3 zaden per lengte]")
    SIQS_GEMETEN = {}
    for d in (30, 34, 38):
        ts = []
        for sd in (11, 12, 13):
            N, p, q = S.random_semiprime(d, random.Random(sd + d))
            g, info = S.siqs(N, verbose=False, seed=sd)
            ts.append(info['t_sieve'] + info['t_la'] + 0.005); ok = g in (p, q)
            pr(f"  {d} cijfers zaad {sd}: totaal {info['t_total']:.3f} s, kern zeef {info['t_sieve']:.3f} + lin.alg {info['t_la']:.3f} (F={info['F']}, M={info['M']}, polynomen {info['polys']}) factor juist: {ok}")
        SIQS_GEMETEN[d] = ts
    pr("  (t_total bevat soms de join-timeout van 5 s per proces uit siqs.py — geen rekentijd; gebruikt wordt zeef + lin.alg + 5 ms)")
else:
    pr("\n[SIQS: gemeten kerntijden (zeef + lin.alg + 5 ms) van 3 zaden per lengte, gemeten met --siqs; de join-timeouts van siqs.py (5 s/proces) zijn uitgesloten]")
siqs_t = {d: sorted(v)[1] for d, v in SIQS_GEMETEN.items()}
pr("  mediaan SIQS (kern): " + ', '.join(f"{d}: {t:.3f} s" for d, t in siqs_t.items()) + "   (fit ronde 20.5 had een vloer van 0,030 s)")
# ---- 3. modelvergelijking (fit ronde 20.5) ----
ecm_fit_old = lambda p: math.exp(-17.507 + 0.872*math.sqrt(2*L(p)*L(L(p))))
siqs_fit_old = lambda m: max(0.03, math.exp(-22.533 + 0.931*math.sqrt(L(m)*L(L(m)))))
rho_model_old = lambda p, bits: 4*math.sqrt(p)*(10.5e-9 if bits < 63 else 41e-9)
pr("\n[Vergelijking meting / model 20.5]  (rho-model 4√p · 41 ns boven 2^63; ECM-fit ln t = −17,51 + 0,872√(2 ln p ln ln p); SIQS-fit c = 0,931)")
pr("digits log10p theta | rho meet  rho model  verh. | ECM meet  ECM model  verh. | SIQS meet | goedkoopst gemeten / model")
cheap_meas = {}; cheap_mod = {}
for r in rows:
    p = 10**r['lp']; m = 10.0**r['d']; bits = L(m, 2)
    rm = rho_model_old(p, bits); em = ecm_fit_old(p); sm = siqs_fit_old(m); st = siqs_t[r['d']]
    meas = {'rho': r['rho_s'], 'ECM': r['ecm_s'], 'SIQS': st}; mod = {'rho': rm, 'ECM': em, 'SIQS': sm}
    wm = min(meas, key=meas.get); wo = min(mod, key=mod.get)
    cheap_meas[(r['d'], r['lp'])] = wm; cheap_mod[(r['d'], r['lp'])] = wo
    pr(f"{r['d']:>3}  {r['lp']:5.1f}  {r['th']:6.3f} | {r['rho_s']:9.2e}{'*' if r['ext'] else ' '} {rm:9.2e} {r['rho_s']/rm:5.2f} | {r['ecm_s']:9.2e} {em:9.2e} {r['ecm_s']/em:5.2f} | {st:8.3f} | {wm:>5s} / {wo:>5s}{'  <-- verschil' if wm != wo else ''}")
pr("  * = rho geëxtrapoleerd (cap 3·10⁷ iteraties): 1,14√p iteraties × gemeten ns/iteratie")
# grenzen
pr("\n[Grenzen in log10 p per cijferlengte, gemeten (interpolatie tussen roosterpunten) tegen model]")
def grens(d, key_a, key_b, src):
    """eerste log10 p (oplopend) waar key_b goedkoper wordt dan key_a; log-lineaire interpolatie tussen roosterpunten."""
    pts = sorted([r for r in rows if r['d'] == d], key=lambda r: r['lp'])
    prev = None
    for r in pts:
        p = 10**r['lp']; m = 10.0**d; bits = L(m, 2)
        if src == 'meet': tt = {'rho': r['rho_s'], 'ECM': r['ecm_s'], 'SIQS': siqs_t[d]}
        else: tt = {'rho': rho_model_old(p, bits), 'ECM': ecm_fit_old(p), 'SIQS': siqs_fit_old(m)}
        g = L(tt[key_a] / tt[key_b])          # > 0 zodra key_b goedkoper is
        if g > 0:
            if prev is None: return f"< {r['lp']:.0f}"
            g0, lp0 = prev; f = -g0 / (g - g0)
            return f"≈ {lp0 + f*(r['lp'] - lp0):.1f}"
        prev = (g, r['lp'])
    return "niet (binnen rooster)"
for d in (30, 34, 38):
    pr(f"  {d} cijfers: rho→ECM gemeten log10 p {grens(d,'rho','ECM','meet')} (model {grens(d,'rho','ECM','model')}); ECM→SIQS gemeten {grens(d,'ECM','SIQS','meet')} (model {grens(d,'ECM','SIQS','model')}); SIQS {siqs_t[d]:.3f} s tegen fit {siqs_fit_old(10.0**d):.3f} s")
# ---- 4. herfit ECM en SIQS met nieuwe punten ----
ecm_old = [(1e9, 5.64e-4), (1e10, 6.02e-4), (1e11, 1.88e-3), (1e13, 6.77e-3), (1e15, 2.09e-2)]      # ronde 20.4 (N < 2^63 .. 2^106)
ecm_new = [(10**r['lp'], r['ecm_s']) for r in rows if r['lp'] >= 9]
def fit_lin(xs, ys):
    n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    sxy = sum((a-mx)*(b-my) for a, b in zip(xs, ys)); sxx = sum((a-mx)**2 for a in xs); sl = sxy/sxx; return my - sl*mx, sl
X = [math.sqrt(2*L(p)*L(L(p))) for p, t in ecm_old + ecm_new]; Y = [L(t) for p, t in ecm_old + ecm_new]
ea, eb = fit_lin(X, Y)
Xn = [math.sqrt(2*L(p)*L(L(p))) for p, t in ecm_new]; Yn = [L(t) for p, t in ecm_new]; ean, ebn = fit_lin(Xn, Yn)
pr(f"\n[Herfit] ECM alle punten (ronde 20.4 + nu, {len(X)} punten): ln t = {ea:.3f} + {eb:.3f}√(2 ln p ln ln p)   (was −17,507 + 0,872); alleen nieuwe 128-bit-punten: {ean:.3f} + {ebn:.3f}")
siqs_pts = [(30, siqs_t[30]), (34, siqs_t[34]), (38, siqs_t[38]), (48, 0.42), (54, 1.35), (60, 4.85), (66, 16.7), (72, 73.7), (78, 338), (84, 1443)]
def Lm(d): lm = d*L(10); return math.sqrt(lm*L(lm))
sa, sb = fit_lin([Lm(d) for d, t in siqs_pts if d >= 48], [L(t) for d, t in siqs_pts if d >= 48])
pr(f"  SIQS-fit (48–84, ongewijzigd): ln t = {sa:.3f} + {sb:.3f}√(ln m ln ln m); gemeten 30/34/38: {siqs_t[30]:.3f}/{siqs_t[34]:.3f}/{siqs_t[38]:.3f} s tegen fit {siqs_fit_old(1e30):.3f}/{siqs_fit_old(1e34):.3f}/{siqs_fit_old(1e38):.3f} (vloer 0,03 s)")
# nieuwe SIQS-vloer: lineaire interpolatie onder 48 cijfers op gemeten punten
def t_siqs_new(m):
    d = math.log10(m)
    if d >= 48: return math.exp(sa + sb*Lm(d))
    pts = [(30, siqs_t[30]), (34, siqs_t[34]), (38, siqs_t[38]), (48, 0.42)]
    if d <= 30: return siqs_t[30]
    for (d1, t1), (d2, t2) in zip(pts, pts[1:]):
        if d1 <= d <= d2: return math.exp(L(t1) + (d-d1)/(d2-d1)*(L(t2)-L(t1)))
    return 0.42
big = [(p, t) for p, t in ecm_old + ecm_new if p >= 1e14]
e1 = sum(L(t) - math.sqrt(2*L(p)*L(L(p))) for p, t in big) / len(big)
pr(f"  ECM-model voor het diagram: theorie-exponent 1 (L_p[½, √2]) met constante gefit op {len(big)} punten p ≥ 10¹⁴: ln t = {e1:.3f} + 1,000√(2 ln p ln ln p); de vrije fit (β = {eb:.2f} < 1) extrapoleert te optimistisch (ronde 20.5) en wordt niet gebruikt")
def t_ecm_new(p): return math.exp(e1 + math.sqrt(2*L(p)*L(L(p)))) if p > 1e6 else 2e-4
rho_ns = sum(r['ns'] for r in rows)/len(rows)
pr(f"  rho boven 2^63: gemeten {rho_ns:.1f} ns per iteratie (model had 41 ns); onder 2^63 blijft 10,5–12,7 ns")
# ---- 5. herteken fasediagram ----
def tijden(m, th):
    sm = math.sqrt(m); p = sm*math.exp(-th); q = sm*math.exp(th)
    d = sm*(math.cosh(th) - 1) + 1; bits = math.log2(m)
    hyp = d * (0.85e-9 if bits < 63 else 2.5e-9)
    rho = 1.14*math.sqrt(p)*(12.7e-9 if bits < 63 else rho_ns*1e-9) * 2.0     # 1,14√p gemiddeld (21.3) × 2 voor mislukte c en spreiding
    proef = (p/L(p) if p > 10 else 1) * 1.9e-9
    hart = 1.3*m**(1/3) * 23e-9
    ecm = t_ecm_new(p) * (1 if bits < 126 else 4)
    siq = t_siqs_new(m)
    return {'hyperbool': hyp, 'rho': rho, 'proefdeling': proef, 'Hart': hart, 'ECM': ecm, 'SIQS': siq}
KLEUR = {'hyperbool': (230,180,40), 'rho': (140,80,200), 'proefdeling': (60,120,220), 'Hart': (70,170,90), 'ECM': (220,90,70), 'SIQS': (120,120,120)}
pr("\n[Nieuw model] grenzen in theta per cijferlengte (vergelijk results/r20_05.txt)")
for dig in (15, 20, 30, 34, 38, 40, 50, 60, 80, 100, 130):
    m = 10.0**dig; thmax = 0.5*L(m/9); prev = None; segs = []
    for i in range(2001):
        th = thmax*i/2000; T = tijden(m, th); w = min(T, key=T.get)
        if w != prev: segs.append((th, w, T[w])); prev = w
    pr(f"  {dig:>3} cijfers: " + '  '.join(f"θ≥{th:5.2f}: {w} ({t:.1e} s)" for th, w, t in segs))
if os.path.exists('results/beelden/14_fasediagram.png') and not os.path.exists('results/beelden/14_fasediagram_v1.png'):
    shutil.copy('results/beelden/14_fasediagram.png', 'results/beelden/14_fasediagram_v1.png')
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
for i in range(mL, W - mR): img.put(i, H - mB, (0,0,0))
for j in range(mT, H - mB): img.put(mL, j, (0,0,0))
for x in range(10, 131, 10):
    i = int(px(x)); img.rect(i, H - mB, i+1, H - mB + 6, (0,0,0)); img.text(i - 6, H - mB + 10, str(x), (0,0,0), 2)
for th in range(0, int(THMAX)+1, 10):
    j = int(py(th)); img.rect(mL - 6, j, mL, j+1, (0,0,0)); img.text(10, j - 4, str(th), (0,0,0), 2)
# gemeten cellen: wit vierkant = gemeten goedkoopste methode (rand in die kleur)
for r in rows:
    x = r['d']; th = r['th']; c = KLEUR[cheap_meas[(r['d'], r['lp'])]]
    cx, cy = int(px(x)), int(py(th)); img.rect(cx-4, cy-4, cx+5, cy+5, (0,0,0)); img.rect(cx-3, cy-3, cx+4, cy+4, c)
rsa = json.load(open('results/rsa_punten.json'))
for r in rsa:
    th = 0.5*L(1 + r['r1']); x = r['cijfers']
    if x <= X1: img.ring(px(x), py(th), 6, 2, (0,0,0)); img.disc(px(x), py(th), 3, (255,255,255))
for m, p, q in ((15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)):
    th = 0.5*L(q/p); img.ring(px(math.log10(m)), py(th), 5, 2, (0,0,0))
y = mT + 10; x = W - 300
for n, (k, c) in enumerate(KLEUR.items(), 1):
    img.rect(x, y, x+18, y+12, c); img.text(x + 26, y + 1, str(n), (0,0,0), 2); y += 20
img.save('results/beelden/14_fasediagram.png')
pr("\nBeeld results/beelden/14_fasediagram.png hertekend (oude versie 14_fasediagram_v1.png): nieuw rho-model (1,14√p × 2, 128-bit ns gemeten), ECM met exponent 1 geijkt op p ≥ 10¹⁴, SIQS gemeten onder 48 cijfers; vierkanten = de gemeten cellen (kleur = gemeten goedkoopste).")
pr("Legenda: " + ', '.join(f"{n} = {k}" for n, k in enumerate(KLEUR, 1)))
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r22_06.txt', 'w').write('\n'.join(out) + '\n')
