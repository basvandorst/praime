"""Ronde 23, idee 1: eindrangschikking van as-paren onder de LOKALE maat.
delta_i = |loodrechte afwijking van punt i t.o.v. de kleinste-kwadratenrechte| / ||P_i||  (schaalvrij per punt).
Rapporteer mediaan en maximum van delta over een m-venster (N = 1000 bij M = 1e4, 1e5; eerste 100 op m) voor:
alle census-paren van 19.3 (schudtoets voor functionele paren), de toren (G_n^2, F_n^2) n = 1..4 (n = 2 = Pythagoras-paar),
exponentiele assen (e^{kb}, e^{ka}) en (ln p, ln q). Beeld 16_drie_assen.png: (b,a), (b^2,a^2), Pythagoras naast elkaar, zelfde venster."""
import sys, math, time, random
sys.path.insert(0, 'code')
from fractions import Fraction as Fr
from r19_common import semipriemen, Img
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
S = semipriemen(400000)
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0); return S[i0:i0+N]
L = math.log; SQ = math.sqrt
E = [
 ('b', lambda a,b: b), ('a', lambda a,b: a), ('p=a-b', lambda a,b: a-b), ('q=a+b', lambda a,b: a+b),
 ('b^2', lambda a,b: b*b), ('a^2', lambda a,b: a*a), ('p^2', lambda a,b: (a-b)**2), ('q^2', lambda a,b: (a+b)**2),
 ('b^3', lambda a,b: b**3), ('a^3', lambda a,b: a**3), ('sqrt b', lambda a,b: SQ(b)), ('sqrt a', lambda a,b: SQ(a)),
 ('ln b', lambda a,b: L(b)), ('ln a', lambda a,b: L(a)), ('ln p', lambda a,b: L(a-b)), ('ln q', lambda a,b: L(a+b)),
 ('ab', lambda a,b: a*b), ('a^2+b^2', lambda a,b: a*a+b*b), ('a/b', lambda a,b: a/b), ('b/a', lambda a,b: b/a),
 ('q/p', lambda a,b: (a+b)/(a-b)), ('ln(q/p)', lambda a,b: L((a+b)/(a-b))), ('a^2/b', lambda a,b: a*a/b), ('b^2/a', lambda a,b: b*b/a),
 ('a-b^2', lambda a,b: a-b*b), ('2ab', lambda a,b: 2*a*b), ('sqrt(ab)', lambda a,b: SQ(a*b)), ('1/b', lambda a,b: 1/b), ('1/a', lambda a,b: 1/a),
 ('a^4', lambda a,b: a**4), ('b^4', lambda a,b: b**4), ('p*q^2', lambda a,b: (a-b)*(a+b)**2), ('a^2 b', lambda a,b: a*a*b),
 ('exp(b/a)', lambda a,b: math.exp(b/a)), ('a ln a', lambda a,b: a*L(a)), ('b ln b', lambda a,b: b*L(b)),
 ('a+b^2', lambda a,b: a+b*b), ('a^2-a', lambda a,b: a*a-a), ('b^2+b', lambda a,b: b*b+b), ('(a-b)^2+(a+b)', lambda a,b: (a-b)**2+(a+b)),
]
def lokaal(pts, exact=False):
    """kleinste-kwadratenrechte Y = s X + c (exact in Fractions als exact=True en alle coordinaten geheel), loodrechte afwijking r_i,
    delta_i = |r_i| / ||P_i||. Geeft (mediaan delta, max delta, globale strook w = (max r - min r)/lengte, |rho|)."""
    n = len(pts)
    if exact:
        X = [Fr(p[0]) for p in pts]; Y = [Fr(p[1]) for p in pts]
    else:
        X = [float(p[0]) for p in pts]; Y = [float(p[1]) for p in pts]
    # schaal per as op de mediaan van |waarde| (oorsprong blijft 0): assen in verschillende eenheden worden vergelijkbaar,
    # en 'relatief t.o.v. de eigen grootte' blijft betekenisvol
    sX = sorted(abs(x) for x in X)[n//2]; sY = sorted(abs(y) for y in Y)[n//2]
    if sX == 0 or sY == 0: return None
    X = [x/sX for x in X]; Y = [y/sY for y in Y]
    mx = sum(X)/n; my = sum(Y)/n
    sxx = sum((x-mx)**2 for x in X); syy = sum((y-my)**2 for y in Y); sxy = sum((x-mx)*(y-my) for x, y in zip(X, Y))
    if sxx == 0 or syy == 0: return None
    s = sxy/sxx; c = my - s*mx
    nrm = math.sqrt(1 + float(s)**2)
    r = [float(y - s*x - c)/nrm for x, y in zip(X, Y)]
    d = sorted(abs(ri)/math.hypot(float(x), float(y)) for ri, x, y in zip(r, X, Y) if (x != 0 or y != 0))
    # lengte langs de rechte: projectie
    u = [(float(x) + float(s)*float(y))/nrm for x, y in zip(X, Y)]
    w = (max(r) - min(r)) / (max(u) - min(u)) if max(u) > min(u) else float('nan')
    rho = abs(float(sxy)) / math.sqrt(float(sxx)*float(syy))
    return d[n//2], d[-1], w, rho
def FG(n, p, q): return (((q**n - p**n)//2)**2, ((q**n + p**n)//2)**2)
rng = random.Random(23)
def paren_census(V):
    """alle geordende census-paren op venster V = [(m,p,q)]; schudtoets: b's herverdeeld, |rho| >= 0,5 -> functioneel, weg."""
    ab = [((p+q)//2, (q-p)//2) for m, p, q in V]
    bs = [b for a, b in ab]; rng.shuffle(bs); sh = [(a, max(1, b % a)) for (a, _), b in zip(ab, bs)]
    res = []
    for i, (nx, fx) in enumerate(E):
        try: Xs = [fx(a, b) for a, b in ab]
        except (ValueError, ZeroDivisionError, OverflowError): continue
        try: Xsh = [fx(a, b) for a, b in sh]
        except (ValueError, ZeroDivisionError, OverflowError): Xsh = None
        for j, (ny, fy) in enumerate(E):
            if i == j: continue
            try:
                Ys = [fy(a, b) for a, b in ab]
                r = lokaal(list(zip(Xs, Ys)))
                if r is None: continue
            except (ValueError, ZeroDivisionError, OverflowError): continue
            rsh = None
            if Xsh is not None:
                try: rsh = lokaal(list(zip(Xsh, [fy(a, b) for a, b in sh])))
                except (ValueError, ZeroDivisionError, OverflowError): rsh = None
            if rsh is not None and rsh[3] >= 0.5: continue   # functioneel paar
            res.append((f"({nx}, {ny})", 'census') + r)
    return res
def paren_extra(V):
    res = []
    for n in (1, 2, 3, 4):
        pts = [FG(n, p, q) for m, p, q in V]
        r = lokaal(pts, exact=True)
        res.append((f"toren n={n} (G_n^2,F_n^2)" + (" = (b^2,a^2)" if n == 1 else " = Pythagoras" if n == 2 else ""), 'toren') + r)
    amax = max((p+q)//2 for m, p, q in V)
    for kk in (1.0, 3.0, 10.0, 30.0):
        k = kk/amax
        pts = [(math.exp(k*(q-p)//2), math.exp(k*(q+p)//2)) for m, p, q in V]
        r = lokaal(pts)
        if r: res.append((f"(e^kb, e^ka) k={kk:g}/a_max", 'exp') + r)
    res.append(("(ln p, ln q)", 'log') + lokaal([(L(p), L(q)) for m, p, q in V]))
    res.append(("(b, a)", 'basis') + lokaal([((q-p)//2, (q+p)//2) for m, p, q in V], exact=True))
    return res
pr("# Ronde 23 idee 1: eindrangschikking onder de lokale maat delta_i = |loodrechte afwijking t.o.v. de kleinste-kwadratenrechte| / ||P_i||")
pr("# (schaalvrij per punt: een punt ver van de oorsprong mag een even grote absolute afwijking hebben als het relatief klein is).")
pr("# Globale maat ter vergelijking: w = (max r - min r)/lengte langs de rechte. Census: 40 uitdrukkingen van ronde 19.3, schudtoets (|rho| >= 0,5 na herverdelen van b -> functioneel paar, weg).")
pr("# Toren en (b,a) exact in Fractions; census- en exp-paren in floats (relatieve precisie 1e-16; w < 1e-12 bij deze paren is niet betrouwbaar).")
pr("# Elke as wordt eerst gedeeld door de mediaan van |waarde| (oorsprong blijft 0), anders winnen paren als (a^4, 1/a) waarvan de ene as de andere verzwelgt. Alleen paren met |rho| >= 0,9 tellen als 'lijn'.")
sets = [("eerste 100 (op m)", S[:100]), ("N = 1000 bij M = 1e4", venster(10000, 1000)), ("N = 1000 bij M = 1e5", venster(100000, 1000))]
alles = {}
for naam, V in sets:
    W = V[-1][0] - V[0][0]
    res = paren_census(V) + paren_extra(V)
    alles[naam] = res
    pr(f"\n=== {naam}: m van {V[0][0]} tot {V[-1][0]} (W = {W}), {len(res)} paren na schudtoets")
    pr(f"{'rang':>4} {'as-paar':<34}{'mediaan delta':>14}{'max delta':>11}{'w globaal':>11}{'|rho|':>9}")
    lijn = [t for t in res if t[5] >= 0.9]
    pr(f"   ({len(lijn)} paren met |rho| >= 0,9)")
    for k, t in enumerate(sorted(lijn, key=lambda t: t[2])[:15]):
        pr(f"{k+1:>4} {t[0]:<34}{t[2]:>14.3e}{t[3]:>11.3e}{t[4]:>11.3e}{t[5]:>9.5f}")
    pr("   -- rangschikking op max delta (slechtste punt):")
    for k, t in enumerate(sorted(lijn, key=lambda t: t[3])[:10]):
        pr(f"{k+1:>4} {t[0]:<34}{t[2]:>14.3e}{t[3]:>11.3e}{t[4]:>11.3e}{t[5]:>9.5f}")
    pr("   -- referenties:")
    for ref in ("(b, a)", "(b^2, a^2)", "toren n=1", "toren n=2", "toren n=3", "toren n=4", "(ln p, ln q)", "(b^3, a^3)", "(b^4, a^4)", "(e^kb, e^ka) k=10"):
        for t in res:
            if t[0].startswith(ref):
                rang_med = 1 + sum(1 for u in lijn if u[2] < t[2]); rang_max = 1 + sum(1 for u in lijn if u[3] < t[3])
                pr(f"     {t[0]:<34} mediaan {t[2]:.3e} (rang {rang_med}/{len(lijn)}), max {t[3]:.3e} (rang {rang_max}), w {t[4]:.3e}, |rho| {t[5]:.6f}")
                break
pr("\nTheorie lokale maat (kleinste-kwadratenrechte ~ Y = X + c_gem): in (b^2, a^2) is r_i = (m_i - c_gem)/sqrt2 en ||P_i|| = sqrt(a^4+b^4) >= a^2 >= m, dus")
pr("delta_i <= (W/2)/(sqrt2 m) ~ 0,35 W/M bij het hyperbooltoppunt (p ~ q), en ~ 0,35 W/(M^2/18) in de p = 3-staart; de mediaan wordt door de staart gedragen.")
pr("Voor de toren n >= 2 is het slechtste punt (p ~ q) altijd ~ n W/(2 sqrt2 M): de lokale maat beloont het uitrekken van de staart niet.")
pr("In (b, a) komt de afwijking van de kromming: de hyperboolband a = sqrt(b^2 + m) heeft sagitta ~ sqrt(M)/2 t.o.v. zijn koorde, dus delta ~ (sqrt M)/(M/3) ~ 3/sqrt M")
pr("(onafhankelijk van W!), terwijl de bandbreedte zelf W/(2a) ~ 3W/M relatief oplevert; voor smalle vensters (W < sqrt M) wint de kromming.")
# beeld
V = venster(10000, 1000); M = V[0][0]; W = V[-1][0] - V[0][0]
panels = [("(b, a)", lambda b, a: (b, a), lambda x, c: math.sqrt(x*x + c)),
          ("(b^2, a^2)", lambda b, a: (b*b, a*a), lambda x, c: x + c),
          ("Pythagoras ((2ab)^2, (a^2+b^2)^2)", lambda b, a: ((2*a*b)**2, (a*a+b*b)**2), lambda x, c: x + c)]
PW, PH, MARG, GAP = 400, 300, 30, 40
img = Img(3*PW + 2*GAP + 2*MARG, 2*PH + 3*MARG + 30)
ink = (30, 40, 60); grijs = (150, 160, 175); rood = (200, 60, 40)
for k, (naam, f, rand) in enumerate(panels):
    pts = [f((q-p)//2, (q+p)//2) for m, p, q in V]
    xs = [float(x) for x, y in pts]; ys = [float(y) for x, y in pts]
    cmin, cmax = (M, M + W) if k < 2 else (M*M, (M+W)**2)
    i_bal = min(range(len(V)), key=lambda i: V[i][2] / V[i][1]); i_tail = max(range(len(V)), key=lambda i: V[i][2])
    for rij in (0, 1):
        if rij == 0:
            x0, x1, y0, y1 = 0.0, max(xs)*1.02, 0.0, max(ys)*1.02
        else:   # zoom op het gebalanceerde uiteinde: x tot 1,5 % van het bereik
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
img.save('results/beelden/16_drie_assen.png')
pr(f"\nBeeld results/beelden/16_drie_assen.png: venster van 1000 semipriemen vanaf M = {M} (W = {W}) in (1) (b, a), (2) (b^2, a^2), (3) Pythagoras-paar; grijs = randen c = M en M+W (resp. M^2, (M+W)^2);")
pr("rode ringen = het meest gebalanceerde punt (q/p minimaal) en het p = 3-punt met de grootste q. Onderste rij (4-6): zoom op de eerste 1,5 % van de x-as (het gebalanceerde uiteinde):")
pr("daar is (b, a) een gekromde band, (b^2, a^2) een rechte strook van zichtbare breedte, en het Pythagoras-paar dezelfde strook — de 'extra rechtheid' van paneel 3 zit alleen in de uitgerekte staart rechtsboven.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r23_01.txt', 'w').write('\n'.join(out) + '\n')
