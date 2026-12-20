"""Ronde 22, idee 1: het Pythagoras-paar. Elke stip (a,b) geeft het primitieve drietal (m, 2ab, a^2+b^2) met (a^2+b^2)^2 - (2ab)^2 = m^2.
Assen X = (2ab)^2, Y = (a^2+b^2)^2: een m-venster [M, M+W] ligt tussen Y = X + M^2 en Y = X + (M+W)^2 (rechte evenwijdige randen).
Alles in exacte gehele rekenkunde (floats verliezen de strook: Y ~ 1e20, breedte ~ 1e10)."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import semipriemen, veld, RIJEN_M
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
def pyth(b, a): return ((2*a*b)**2, (a*a + b*b)**2)
def kwad(b, a): return (b*b, a*a)
def lin(b, a): return (b, a)
pr("# Ronde 22 idee 1: het Pythagoras-paar X = (2ab)^2, Y = (a^2+b^2)^2; Y - X = m^2 exact (elke stip is het primitieve drietal (m, 2ab, a^2+b^2), bekend)")
pr("# Maten: w45 = (max-min van y-x)/(max-min van x+y) (exact, lijnen hebben helling 1); 1-rho exact; hoek = PCA-hoek (graden, 45 = strook langs de diagonaal);")
pr("#        top1% = variantie-aandeel van de 1 % verste punten langs de as; PR = participatieverhouding (1 = alle punten dragen gelijk, ->0 = enkele punten domineren);")
pr("#        wig = sd dwars ver/dichtbij (1 = strook); w_rob = mediaan |dwars| / interkwartielafstand langs (schaalvrij per punt).")
pr("\nAfleiding: breedte dwars = (M+W)^2 - M^2 ~ 2MW; lengte langs ~ Y_max ~ (a_max^2+b_max^2)^2 ~ (M^2/18)^2 = M^4/324 (a_max ~ b_max ~ M/6 bij p = 3);")
pr("dus w45 ~ 648 W/M^3: gamma = 3 (W ~ N ln M / ln ln M geeft een log-correctie). Vergelijk (b^2, a^2): w = W/(2(a_max^2-a_min^2)) ~ 18 W/M^2, gamma = 2.")
Ms = [1000, 3000, 10000, 30000, 100000, 300000]
pr(f"\n{'M':>7}{'W':>7} | {'paar':<10}{'w45':>11}{'1-rho':>11}{'hoek':>7}{'top1%':>7}{'PR':>7}{'wig':>8}{'w_rob':>10}")
res = {}
for M in Ms:
    V = venster(M, 1000); W = V[-1][0] - V[0][0]
    for naam, f in (("(b,a)", lin), ("(b^2,a^2)", kwad), ("Pythagoras", pyth)):
        pts = [f((q-p)//2, (q+p)//2) for m, p, q in V]
        mt = maten(pts); res[(M, naam)] = mt
        pr(f"{M:>7}{W:>7} | {naam:<10}{mt['w45']:>11.3e}{mt['rho1']:>11.2e}{mt['hoek']:>7.2f}{mt['top']:>7.3f}{mt['pr']:>7.3f}{mt['wig']:>8.2f}{mt['wrob']:>10.3e}")
    amax = max((q+p)//2 for m,p,q in V); bmax = max((q-p)//2 for m,p,q in V)
    pr(f"{'':>15} | voorspeld Pythagoras w45 = 2MW/Y_max = {2*M*W/((amax*amax+bmax*bmax)**2):.3e}; 648 W/M^3 = {648*W/M**3:.3e}")
def gam(naam, idx):
    X = [math.log(M) for M in Ms[idx:]]; Yv = [math.log(res[(M, naam)]['w45']) for M in Ms[idx:]]
    n = len(X); mx = sum(X)/n; my = sum(Yv)/n
    return -sum((x-mx)*(y-my) for x, y in zip(X, Yv)) / sum((x-mx)**2 for x in X)
pr("\nSchaalexponent gamma van w45 (alle M / M >= 3e4):")
for naam in ("(b,a)", "(b^2,a^2)", "Pythagoras"):
    pr(f"  {naam:<10} gamma = {gam(naam, 0):.2f} / {gam(naam, 3):.2f}")
pr("\nOntaarding: in het Pythagoras-paar daalt de participatieverhouding en stijgt het top-1 %-aandeel: de lengte van de wolk wordt gedragen door de")
pr("stippen met de grootste q (p = 3-rij), de rest zit samengeperst bij de oorsprong. De randen zijn wél exact recht en evenwijdig (wig ~ 1 is niet")
pr("van toepassing omdat de dwarse breedte 2MW constant is; de wig-maat meet hier alleen hoe de m-waarden over de as verdeeld zijn).")
# eerste 100 en puzzelrijen
pr("\nEerste 100 oneven semipriemen (m = 15 ... 533) en de 7 puzzelrijen:")
V = S[:100]
for naam, f in (("(b,a)", lin), ("(b^2,a^2)", kwad), ("Pythagoras", pyth)):
    mt = maten([f((q-p)//2, (q+p)//2) for m, p, q in V])
    pr(f"  eerste 100  {naam:<10} w45 {mt['w45']:.3e}  1-rho {mt['rho1']:.2e}  top1% {mt['top']:.3f}  PR {mt['pr']:.3f}  w_rob {mt['wrob']:.3e}")
R = [(m, p, q) for m, p, q in S if m in RIJEN_M]
for naam, f in (("(b,a)", lin), ("(b^2,a^2)", kwad), ("Pythagoras", pyth)):
    mt = maten([f((q-p)//2, (q+p)//2) for m, p, q in R])
    pr(f"  puzzelrijen {naam:<10} w45 {mt['w45']:.3e}  1-rho {mt['rho1']:.2e}  top1% {mt['top']:.3f}  PR {mt['pr']:.3f}")
pr("  drietallen van de puzzelrijen (m, 2ab, a^2+b^2): " + ', '.join(f"({m}, {2*((q+p)//2)*((q-p)//2)}, {((q+p)//2)**2+((q-p)//2)**2})" for m, p, q in R))
# controle op het veld: elk drietal primitief en kloppend
V13 = veld(); fouten = sum(1 for a, b, m, p, q, fl in V13 if (a*a+b*b)**2 - (2*a*b)**2 != m*m or math.gcd(2*a*b, a*a+b*b) != 1)
pr(f"\nControle veld (13 861 stippen): drietallen kloppend en primitief, fouten = {fouten}")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r22_01.txt', 'w').write('\n'.join(out) + '\n')
