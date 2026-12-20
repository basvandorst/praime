"""Ronde 20, idee 1: schaalwet van de strookbreedte w(M) per as-paar voor vensters van N opeenvolgende oneven semipriemen bij M.
w = PCA-dwars/langs (band uit r19_common). Fit w ∝ M^-gamma. Zonder m in de assen."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
S = semipriemen(400000)
L = math.log; SQ = math.sqrt
PAREN = [
 ('(b, a)',            lambda a,b,p,q: (b, a)),
 ('(b^2, a^2)',        lambda a,b,p,q: (b*b, a*a)),
 ('(sqrt b, sqrt a)',  lambda a,b,p,q: (SQ(b), SQ(a))),
 ('(b^3, a^3)',        lambda a,b,p,q: (b**3, a**3)),
 ('(b^4, a^4)',        lambda a,b,p,q: (b**4, a**4)),
 ('(ln p, ln q)',      lambda a,b,p,q: (L(p), L(q))),
 ('(p, q)',            lambda a,b,p,q: (p, q)),
 ('(1/p, q)',          lambda a,b,p,q: (1/p, q)),
 ('(ln b, ln a)',      lambda a,b,p,q: (L(b), L(a))),
 ('(b^2, a^2 b)',      lambda a,b,p,q: (b*b, a*a*b)),
 ('(b^3, a^2 b)',      lambda a,b,p,q: (b**3, a*a*b)),
 ('(ln p, ln a)',      lambda a,b,p,q: (L(p), L(a))),
 ('(p^2, q^2)',        lambda a,b,p,q: (p*p, q*q)),
 ('(b^2/a, a)',        lambda a,b,p,q: (b*b/a, a)),
]
def band_std(pts):
    """band na herschaling van beide assen naar bereik 1 (as-schaal-invariant; |rho| verandert niet, w wel)."""
    xs=[p[0] for p in pts]; ys=[p[1] for p in pts]; rx=max(xs)-min(xs); ry=max(ys)-min(ys)
    return band([((x-min(xs))/rx, (y-min(ys))/ry) for x,y in pts])
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0)
    return S[i0:i0+N]
def fit_gamma(Ms, ws):
    X = [L(M) for M in Ms]; Y = [L(w) for w in ws]; n = len(X)
    mx = sum(X)/n; my = sum(Y)/n
    sl = sum((x-mx)*(y-my) for x, y in zip(X, Y)) / sum((x-mx)**2 for x in X)
    return -sl
pr("# Ronde 20 idee 1: schaalwet w(M) per as-paar; vensters van N opeenvolgende oneven semipriemen vanaf M; w = PCA-strookbreedte (dwars/langs), rho = |corr|")
pr("Let op: w is niet schaal-invariant (een steile lijn y = M x krijgt w/M); daarom ook w_std = w na herschaling van beide assen naar bereik 1. |rho| is wel schaal-invariant.")
pr("Afleiding: (b^2,a^2): y = x + m, strook W breed, lengte ~ a_max^2 ~ (M/6)^2 -> w = W/(2(a_max^2 - a_min^2)) ~ 18 W/M^2, W ~ N/dichtheid ~ N ln M/ln ln M -> gamma = 2 (min log-correctie).")
pr("           (b,a): hyperbool-band, dwars = sagitta ~ sqrt(M), langs ~ M/6 -> gamma = 1/2.   (ln p, ln q): y = ln m - x, dwars W/M, langs ~ (1/2) ln M -> gamma = 1 (min log).")
pr("           (1/p, q): q = m x, waaier door de oorsprong met hoekspreiding W/M -> gamma = 1.   (b^k,a^k), k>2: randen y = (x^(2/k)+m)^(k/2), gebogen; grootste punten domineren.")
Ms = [1000, 3000, 10000, 30000, 100000, 300000]
for N in (1000, 100):
    pr(f"\n=== N = {N}")
    kop = f"{'as-paar':<18}" + ''.join(f"{'M='+str(M):>12}" for M in Ms) + f"{'gamma':>8}  {'rho(M=3e5)':>11}"
    pr(kop)
    res = []
    for naam, f in PAREN:
        ws = []; rl = None
        for M in Ms:
            V = venster(M, N)
            pts = [f((p+q)//2, (q-p)//2, p, q) for m, p, q in V]
            w, r = band(pts); ws.append(w); rl = r; wst = band_std(pts)[0]
        g = fit_gamma(Ms, ws)
        res.append((naam, ws, g, rl, wst))
        pr(f"{naam:<18}" + ''.join(f"{w:>12.2e}" for w in ws) + f"{g:>8.3f}  {rl:>11.6f}  w_std(3e5)={wst:.2e}")
    best = sorted(res, key=lambda t: t[1][-1])[:3]
    pr("  kleinste w bij M=3e5: " + ', '.join(f"{t[0]} w={t[1][-1]:.2e} rho={t[3]:.6f}" for t in best))
    best = sorted(res, key=lambda t: t[4])[:3]
    pr("  kleinste w_std bij M=3e5 (schaal-eerlijk): " + ', '.join(f"{t[0]} w_std={t[4]:.2e} rho={t[3]:.6f}" for t in best))
    best = sorted(res, key=lambda t: -t[3])[:3]
    pr("  hoogste |rho| bij M=3e5: " + ', '.join(f"{t[0]} rho={t[3]:.7f}" for t in best))
    pr("  steilste gamma: " + ', '.join(f"{t[0]} gamma={t[2]:.2f}" for t in sorted(res, key=lambda t: -t[2])[:3]))
# controle van de formule voor (b^2,a^2) en van W ~ N ln M
pr("\n=== Controle (b^2,a^2): exact w = W/(2(a_max^2 - a_min^2)) tegen gemeten; W en 18W/M^2")
for N in (1000,):
    for M in Ms:
        V = venster(M, N); W = V[-1][0] - V[0][0]
        pts = [((q-p)//2, (p+q)//2) for m, p, q in V]
        amax = max(a for b, a in pts); amin = min(a for b, a in pts)
        w, r = band([(b*b, a*a) for b, a in pts])
        pr(f"  M={M:>7} W={W:>6} a_max={amax:>6} a_min={amin:>4}  gemeten w={w:.3e}  exact={W/(2*(amax**2-amin**2)):.3e}  18W/M^2={18*W/M**2:.3e}  W/(N ln M)={W/(N*L(M)):.3f}")
# randrechtheid: voor (b^k, a^k) is de bovenrand y = (x^(2/k)+m_max)^(k/2); meet de kromming als relatieve afwijking van de koorde
pr("\n=== Randkromming (b^k,a^k), M=1e4, N=1000: max afstand van de theoretische bovenrand tot zijn koorde, gedeeld door de koordelengte")
V = venster(10000, 1000); mmax = V[-1][0]; bmax = max((q-p)//2 for m,p,q in V)
for k in (1, 1.5, 2, 3, 4):
    xs = [ (bmax*i/200)**k for i in range(201) ]
    ys = [ ((x**(2/k)) + mmax)**(k/2) for x in xs ]
    x0,y0,x1,y1 = xs[0],ys[0],xs[-1],ys[-1]; Ld = math.hypot(x1-x0, y1-y0)
    dev = max(abs((y1-y0)*x - (x1-x0)*y + x1*y0 - y1*x0)/Ld for x, y in zip(xs, ys))
    pr(f"  k={k:<4} relatieve sagitta van de rand = {dev/Ld:.2e}" + ("  (exact recht)" if k == 2 else ""))
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r20_01.txt', 'w').write('\n'.join(out) + '\n')
