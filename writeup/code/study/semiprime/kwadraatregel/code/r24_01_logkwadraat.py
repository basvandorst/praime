"""Ronde 24, idee 1: globaal tegen lokaal — (ln p, ln q) versus (b^2, a^2) versus (b, a).
Vensters N = 1000 bij M = 1e3 ... 3e5 en de eerste 100 / 1000 op m. Maten: globale PCA-strookbreedte w (= (max r - min r)/lengte langs de
kleinste-kwadratenrechte), lokale delta_i = |r_i|/||P_i|| (mediaan en max); |rho|. Theorie: (b^2,a^2) w = W/(2(a_max^2 - a_min^2)) ~ 18 W/M^2,
delta_max ~ W/(2 sqrt2 M); (ln p, ln q) w ~ ln(1+W/M)/ln(M/9) ~ W/(M ln(M/9)), delta_max ~ W/(2 M ln M); (b,a) w ~ 3/sqrt M (sagitta).
Beeld 17_log_tegen_kwadraat.png."""
import sys, math, time
sys.path.insert(0, 'code')
from fractions import Fraction as Fr
from r19_common import semipriemen, Img
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
S = semipriemen(700000)
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0); return S[i0:i0+N]
L = math.log
def lokaal(pts, exact=False, schaal=True):
    n = len(pts)
    if exact: X = [Fr(p[0]) for p in pts]; Y = [Fr(p[1]) for p in pts]
    else: X = [float(p[0]) for p in pts]; Y = [float(p[1]) for p in pts]
    if schaal:
        sX = sorted(abs(x) for x in X)[n//2]; sY = sorted(abs(y) for y in Y)[n//2]
        X = [x/sX for x in X]; Y = [y/sY for y in Y]
    mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); syy = sum((y-my)**2 for y in Y); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    s = sxy/sxx; c = my - s*mx; nrm = math.sqrt(1 + float(s)**2)
    r = [float(y - s*x - c)/nrm for x, y in zip(X, Y)]
    d = sorted(abs(ri)/math.hypot(float(x), float(y)) for ri, x, y in zip(r, X, Y))
    u = [(float(x) + float(s)*float(y))/nrm for x, y in zip(X, Y)]
    w = (max(r) - min(r)) / (max(u) - min(u))
    rho = abs(float(sxy)) / math.sqrt(float(sxx)*float(syy))
    return dict(med=d[n//2], max=d[-1], w=w, rho=rho)
PAREN = [("(b, a)", lambda m,p,q: ((q-p)//2, (q+p)//2), True),
         ("(b^2, a^2)", lambda m,p,q: (((q-p)//2)**2, ((q+p)//2)**2), True),
         ("(ln p, ln q)", lambda m,p,q: (L(p), L(q)), False)]
pr("# Ronde 24 idee 1: (ln p, ln q) tegen (b^2, a^2) tegen (b, a): globale strookbreedte w en lokale afwijking delta (mediaan, max) per venster.")
pr("# w en delta als in 23.1 (assen op mediaan geschaald; voor (ln p, ln q) ook ongeschaald, omdat beide assen al dezelfde eenheid hebben).")
pr("# Theorie: (b^2,a^2): w = W/(2(a_max^2-a_min^2)), delta_max ~ W/(2 sqrt2 M); (ln p, ln q): w ~ ln(1+W/M)/ln(M/9), delta_max ~ W/(2 M ln M); (b,a): w ~ 3/sqrt M.")
sets = [("eerste 100", S[:100]), ("eerste 1000", S[:1000])] + [(f"N=1000 bij M={M0}", venster(M0, 1000)) for M0 in (1000, 3000, 10000, 30000, 100000, 300000)]
res = {}
pr(f"\n{'venster':<22}{'M':>8}{'W':>7} | {'paar':<14}{'w':>11}{'w theorie':>11}{'delta_med':>11}{'delta_max':>11}{'d_max theor':>12}{'|rho|':>10}")
for naam, V in sets:
    M = V[0][0]; W = V[-1][0] - V[0][0]; Mg = (V[0][0] + V[-1][0])/2
    amax = max((q+p)//2 for m,p,q in V); amin = min((q+p)//2 for m,p,q in V)
    for pn, f, ex in PAREN:
        r = lokaal([f(*t) for t in V], exact=ex)
        if pn == "(b, a)": wt = 3/math.sqrt(Mg); dt = float('nan')
        elif pn == "(b^2, a^2)": wt = W/(2*(amax**2 - amin**2)); dt = W/(2*math.sqrt(2)*Mg)
        else: wt = math.log(1 + W/M)/math.log(Mg/9); dt = W/(2*Mg*math.log(Mg))
        res[(naam, pn)] = r
        pr(f"{naam:<22}{M:>8}{W:>7} | {pn:<14}{r['w']:>11.3e}{wt:>11.3e}{r['med']:>11.3e}{r['max']:>11.3e}{dt:>12.3e}{r['rho']:>10.6f}")
    r2 = lokaal([(L(p), L(q)) for m,p,q in V], schaal=False)
    pr(f"{'':<22}{'':>8}{'':>7} | {'(ln p, ln q) ongeschaald':<14}{r2['w']:>11.3e}{'':>11}{r2['med']:>11.3e}{r2['max']:>11.3e}")
# schaalwetten tussen M = 1e4 en 3e5
pr("\nSchaalexponenten gamma (w of delta ~ M^-gamma bij vaste N = 1000, W ~ N ln M dus W/M daalt ook) tussen M = 1e4 en M = 3e5:")
def gam(pn, key):
    a = res[("N=1000 bij M=10000", pn)][key]; b = res[("N=1000 bij M=300000", pn)][key]
    return -math.log(b/a)/math.log(30)
for pn, _, _ in PAREN:
    pr(f"  {pn:<14}: gamma(w) = {gam(pn,'w'):.2f}, gamma(delta_med) = {gam(pn,'med'):.2f}, gamma(delta_max) = {gam(pn,'max'):.2f}")
pr("  Verwacht (W ~ 1000 ln M, dus W zelf groeit als ln M): (b^2,a^2) w ~ W/M^2 -> gamma ~ 2 - klein, delta ~ W/M -> ~1; (ln p, ln q): w ~ W/(M ln M) en delta ~ W/(M ln M) -> ~1 + klein; (b,a): w ~ M^-1/2.")
# verhouding lokaal
pr("\nVerhouding delta_max (b^2,a^2) / delta_max (ln p, ln q) per venster tegen theorie 0,71 ln M:")
for naam, V in sets:
    Mg = (V[0][0] + V[-1][0])/2
    a = res[(naam, "(b^2, a^2)")]['max']; b = res[(naam, "(ln p, ln q)")]['max']
    pr(f"  {naam:<22}: gemeten {a/b:6.2f}, theorie {0.707*math.log(Mg):6.2f}")
# beeld
V = venster(10000, 1000); M = V[0][0]; W = V[-1][0] - V[0][0]
panels = [("(ln p, ln q)", lambda p, q: (L(p), L(q)), lambda x, c: math.log(c) - x),
          ("(b^2, a^2)", lambda p, q: (((q-p)//2)**2, ((q+p)//2)**2), lambda x, c: x + c),
          ("(b, a)", lambda p, q: ((q-p)//2, (q+p)//2), lambda x, c: math.sqrt(x*x + c))]
PW, PH, MARG, GAP = 400, 300, 30, 40
img = Img(3*PW + 2*GAP + 2*MARG, 2*PH + 3*MARG + 30)
ink = (30, 40, 60); grijs = (150, 160, 175); rood = (200, 60, 40)
for k, (naam, f, rand) in enumerate(panels):
    pts = [f(p, q) for m, p, q in V]
    xs = [float(x) for x, y in pts]; ys = [float(y) for x, y in pts]
    cmin, cmax = M, M + W
    i_bal = min(range(len(V)), key=lambda i: V[i][2] / V[i][1]); i_tail = max(range(len(V)), key=lambda i: V[i][2])
    for rij in (0, 1):
        if rij == 0:
            x0, x1 = min(xs)*0.98 if k == 0 else 0.0, max(xs)*1.02; y0, y1 = (min(ys)*0.98 if k == 0 else 0.0), max(ys)*1.02
        else:   # zoom op het gebalanceerde uiteinde
            if k == 0:   # ln p dicht bij ln sqrt m: laatste 10 % van de x-as
                x1 = max(xs)*1.002; x0 = max(xs) - 0.1*(max(xs) - min(xs)); y1 = rand(x0, cmax)*1.002; y0 = rand(x1, cmin)*0.998
            else:
                x1 = 0.015*max(xs); x0 = 0.0; y0 = rand(0.0, cmin)*0.97; y1 = rand(x1, cmax)*1.03
        ox = MARG + k*(PW + GAP); oy = MARG + rij*(PH + MARG)
        def px(x): return ox + int((x - x0)/(x1 - x0)*(PW - 1))
        def py(y): return oy + PH - 1 - int((y - y0)/(y1 - y0)*(PH - 1))
        img.rect(ox, oy, ox + PW, oy + PH, (248, 249, 251))
        for c in (cmin, cmax):
            for i in range(PW):
                x = x0 + (x1 - x0)*i/(PW - 1)
                try: y = rand(x, c)
                except ValueError: continue
                if y0 <= y <= y1: img.put(ox + i, py(y), grijs)
        for x, y in zip(xs, ys):
            if x0 <= x <= x1 and y0 <= y <= y1: img.disc(px(x), py(y), 1.6 if rij else 1.2, ink)
        for i in (i_bal, i_tail):
            if x0 <= xs[i] <= x1 and y0 <= ys[i] <= y1: img.ring(px(xs[i]), py(ys[i]), 6, 2, rood)
        img.text(ox, oy + PH + 6, str(k + 1 + 3*rij), ink, 3)
img.save('results/beelden/17_log_tegen_kwadraat.png')
pr(f"\nBeeld results/beelden/17_log_tegen_kwadraat.png: venster van 1000 semipriemen vanaf M = {M} (W = {W}); panelen (1) (ln p, ln q), (2) (b^2, a^2), (3) (b, a);")
pr("grijs = randen c = M en M+W; rode ringen = meest gebalanceerde punt en het p = 3-punt met grootste q; onderste rij (4-6) = zoom op het gebalanceerde uiteinde")
pr("(voor (ln p, ln q) de laatste 10 % van de ln p-as, voor de andere de eerste 1,5 % van de x-as).")
pr("\nEindconclusie front 1: twee optima omdat het twee vragen zijn. GLOBAAL (hoe smal is de strook ten opzichte van haar lengte) wint (b^2, a^2):")
pr("de strook y = x + m heeft exact rechte evenwijdige randen en breedte W/(2(a_max^2 - a_min^2)) ~ 18 W/M^2, omdat de lengte van de strook als M^2 groeit.")
pr("LOKAAL (hoe ver ligt elk punt van de rechte ten opzichte van zijn eigen afstand tot de oorsprong) wint (ln p, ln q): daar is de afstand tot de rechte")
pr("(ln m - ln m_gem)/sqrt2 <= W/(2 sqrt2 M) voor ieder punt, en de norm sqrt(ln^2 p + ln^2 q) >= ln m/sqrt2, dus delta <= W/(2 M ln M); in (b^2, a^2) is de")
pr("afwijking even groot maar de norm van het gebalanceerde punt slechts ~m, dus delta ~ W/(2 sqrt2 M), een factor 0,71 ln M slechter. De logaritme is de enige")
pr("transformatie die de vermenigvuldiging pq = m in een optelling omzet (ln p + ln q = ln m): elke stip is dan even ver van haar rechte, terwijl het")
pr("kwadraat (f^2 - b^2 = m) de hyperbool in een rechte omzet maar de stippen langs de rechte uitrekt. Beide zijn bekende identiteiten; nieuw is de")
pr("kwantificering dat ze precies de factor 0,71 ln M verschillen en dat geen as-paar in beide maten tegelijk wint (23.1: (b^2, a^2) rang 5 en 8 van 275).")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r24_01.txt', 'w').write('\n'.join(out) + '\n')
