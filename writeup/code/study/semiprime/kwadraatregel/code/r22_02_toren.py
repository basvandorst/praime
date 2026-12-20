"""Ronde 22, idee 2: de toren van identiteiten F_n^2 - G_n^2 = m^n met F_n = ((a+b)^n + (a-b)^n)/2 = (q^n + p^n)/2, G_n = (q^n - p^n)/2.
Assen (G_n^2, F_n^2): m-venster tussen Y = X + M^n en Y = X + (M+W)^n. Afleiding gamma(n) = n+1 en toets van de ontaarding. Exacte gehele rekenkunde."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import semipriemen, RIJEN_M
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
S = semipriemen(400000)
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0); return S[i0:i0+N]
def isq(n): return math.isqrt(n)
def maten(pts):
    """Exacte maten voor punten met lijnen van helling 1 (y = x + c): w45 = spreiding van (y-x) / spreiding van (x+y);
    1-rho exact uit de covarianties; PCA-hoek (float) ter controle; ontaarding: variantie-aandeel top 1 % langs, participatieverhouding,
    wig = sd dwars ver/dichtbij, robuust w = mediaan |dwars-med| / IQR langs."""
    n = len(pts); X = [p[0] for p in pts]; Y = [p[1] for p in pts]
    sx, sy = sum(X), sum(Y)
    sxx = n*sum(x*x for x in X) - sx*sx; syy = n*sum(y*y for y in Y) - sy*sy; sxy = n*sum(x*y for x, y in zip(X, Y)) - sx*sy
    een_min_rho2 = (sxx*syy - sxy*sxy) / (sxx*syy)   # exact-ish (Python int -> float van de verhouding)
    from fractions import Fraction
    fr = Fraction(sxx*syy - sxy*sxy, sxx*syy); een_min_rho = float(fr) / 2 if fr < Fraction(1, 1000) else 1 - math.sqrt(1 - float(fr))
    hoek = 0.5 * math.atan2(2*sxy, sxx - syy) * 180 / math.pi if sxx != syy or sxy else float('nan')
    d = [y - x for x, y in zip(X, Y)]; u = [x + y for x, y in zip(X, Y)]
    w45 = (max(d) - min(d)) / (max(u) - min(u))
    # ontaarding langs de as
    um = sum(u) / n; uu = sorted((v - um)**2 for v in u); tot = sum(uu)
    top = sum(uu[-max(1, n//100):]) / tot
    pr_ = tot*tot / (n * sum(v*v for v in uu))
    us = sorted(zip(u, d)); k = n // 3
    sd = lambda L: (sum((v - sum(L)/len(L))**2 for v in L) / len(L))**0.5
    wig = sd([dd for _, dd in us[-k:]]) / max(1e-300, sd([dd for _, dd in us[:k]]))
    ds = sorted(d); med = ds[n//2]; rob = sorted(abs(v - med) for v in d)[n//2]; usrt = sorted(u); iqr = usrt[3*n//4] - usrt[n//4]
    return dict(w45=w45, rho1=een_min_rho, hoek=hoek, top=top, pr=pr_, wig=wig, wrob=rob/iqr if iqr else float('nan'))

def FG(n, p, q): return (((q**n - p**n)//2)**2, ((q**n + p**n)//2)**2)
pr("# Ronde 22 idee 2: toren (G_n^2, F_n^2) met F_n = (q^n+p^n)/2, G_n = (q^n-p^n)/2, F_n^2 - G_n^2 = (pq)^n = m^n; n = 1: (b^2, a^2); n = 2: Pythagoras-paar")
pr("# Afleiding: dwarse breedte (M+W)^n - M^n ~ n M^(n-1) W; lengte ~ F_n(max)^2 ~ (q_max^n/2)^2 ~ (M/3)^(2n)/4; dus w45 ~ 4 n 3^(2n) W / M^(n+1): gamma(n) = n+1 (min log).")
pr("# Maten als in idee 1 (w45 exact, 1-rho exact, top1 %, participatieverhouding PR, w_rob = mediaan |dwars| / IQR langs).")
Ms = [1000, 3000, 10000, 30000, 100000, 300000]
res = {}
pr(f"\n{'M':>7}{'W':>7} | {'n':>2}{'w45':>11}{'1-rho':>11}{'top1%':>7}{'PR':>7}{'w_rob':>10}{'voorspeld':>11}")
for M in Ms:
    V = venster(M, 1000); W = V[-1][0] - V[0][0]; qmax = max(q for m,p,q in V)
    for n in (1, 2, 3, 4):
        pts = [FG(n, p, q) for m, p, q in V]; mt = maten(pts); res[(M, n)] = mt
        Ymax = max(y for x, y in pts); voorsp = ((M+W)**n - M**n) / Ymax
        pr(f"{M:>7}{W:>7} | {n:>2}{mt['w45']:>11.3e}{mt['rho1']:>11.2e}{mt['top']:>7.3f}{mt['pr']:>7.3f}{mt['wrob']:>10.3e}{voorsp:>11.3e}")
def gam(n, idx):
    X = [math.log(M) for M in Ms[idx:]]; Yv = [math.log(res[(M, n)]['w45']) for M in Ms[idx:]]
    k = len(X); mx = sum(X)/k; my = sum(Yv)/k
    return -sum((x-mx)*(y-my) for x, y in zip(X, Yv)) / sum((x-mx)**2 for x in X)
def gamr(n, idx):
    X = [math.log(M) for M in Ms[idx:]]; Yv = [math.log(res[(M, n)]['wrob']) for M in Ms[idx:]]
    k = len(X); mx = sum(X)/k; my = sum(Yv)/k
    return -sum((x-mx)*(y-my) for x, y in zip(X, Yv)) / sum((x-mx)**2 for x in X)
pr("\nSchaalexponenten (M >= 3e4): gamma van w45 en van w_rob, theorie n+1 voor w45:")
for n in (1, 2, 3, 4):
    pr(f"  n = {n}: gamma(w45) = {gam(n, 3):.2f} (theorie {n+1}), gamma(w_rob) = {gamr(n, 3):.2f}; PR bij M = 3e5: {res[(300000, n)]['pr']:.3f}, top1% {res[(300000, n)]['top']:.3f}")
pr("\nIs dit echte rechtheid of ontaarding? Toets: herschaal elke as monotoon zodat de punten langs de as gelijk verdeeld zijn (rangen) -- dan is de")
pr("dwarse breedte in rang-eenheden de echte informatie. Omdat alle punten exact op lijnen y = x + c liggen met c in [M^n, (M+W)^n], is het aantal")
pr("onderscheidbare 'niveaus' c precies het aantal verschillende m (= N): de strook bevat voor elke n dezelfde N lijnen. Wat verandert is alleen de")
pr("schaal langs de as. Meting: mediaan van de relatieve dwarsafwijking per punt |c_i - c_med| / u_i (lokaal, per punt in plaats van per wolk):")
for M in (10000, 300000):
    V = venster(M, 1000)
    for n in (1, 2, 3, 4):
        pts = [FG(n, p, q) for m, p, q in V]; c = sorted(y - x for x, y in pts); cm = c[len(c)//2]
        loc = sorted(abs((y - x) - cm) / (x + y) for x, y in pts)
        pr(f"  M = {M}, n = {n}: mediaan lokale afwijking {loc[len(loc)//2]:.3e}, 90e percentiel {loc[int(0.9*len(loc))]:.3e}, maximum {loc[-1]:.3e} (punt met kleinste q)")
pr("\nDe lokale maat is voor n >= 2 bij het grootste punt klein maar bij de kleinste punten (p en q beide ~ sqrt m) juist groot: (M+W)^n - M^n gedeeld door")
pr("F_n^2 ~ (2 m^(n/2))^2/4 = m^n geeft ~ n W / M, onafhankelijk van n. De 'winst' van hogere n zit dus uitsluitend in de uitgerekte p = 3-staart.")
pr("\nEerlijke conclusie front 1: zowel w45 als w_rob schalen als M^-(n+1), en de participatieverhouding blijft ~0,26 voor n >= 2: globaal (per wolk)")
pr("maakt de toren de reeks dus echt willekeurig 'recht', dat is geen PCA-artefact. Maar lokaal (per punt, dwars gedeeld door de eigen afstand tot de")
pr("oorsprong) is de afwijking van de gebalanceerde punten ~ n W/M voor elke n, en het maximum groeit zelfs met n: alle winst komt uit het uitrekken van")
pr("de p = 3-staart (lengte ~ q_max^(2n)). De zinvolle maat is dus de lokale relatieve afwijking; daarmee is geen n beter dan n = 1 en blijft (b^2, a^2)")
pr("het optimum: globaal w ~ 18 W/M^2, lokaal ~ W/M, met exact rechte evenwijdige randen. Front 1 is hiermee definitief gesloten.")
R = [(m, p, q) for m, p, q in S if m in RIJEN_M]
for n in (1, 2, 3):
    mt = maten([FG(n, p, q) for m, p, q in R])
    pr(f"  puzzelrijen n = {n}: w45 {mt['w45']:.3e}, 1-rho {mt['rho1']:.2e}, PR {mt['pr']:.3f} -- geen lijn")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r22_02.txt', 'w').write('\n'.join(out) + '\n')
