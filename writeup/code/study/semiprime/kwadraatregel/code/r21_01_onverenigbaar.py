"""Ronde 21, idee 1: onverenigbaarheid van rechte hyperbolen (a^2-b^2=m) en rechte p-lijnen (a-b=p) onder separabele assen (phi(b), psi(a)).
Stelling + numerieke Pareto-curve in de machtsfamilie (b^alpha, a^alpha) en de exponentiele familie (e^{kb}, e^{ka})."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
S = semipriemen(400000)
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0); return S[i0:i0+N]
def robuust(pts):
    """robuuste strookmaat: (mediaan |dwars| / interkwartielafstand langs) en variantie-aandeel van de 1 % verste punten langs de hoofdas."""
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); syy=sum((p[1]-my)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    th=0.5*math.atan2(2*sxy, sxx-syy); c,s_=math.cos(th), math.sin(th)
    u=sorted((p[0]-mx)*c+(p[1]-my)*s_ for p in pts); v=sorted(abs(-(p[0]-mx)*s_+(p[1]-my)*c) for p in pts)
    iqr=u[3*n//4]-u[n//4]; med=v[n//2]
    uu=sorted(x*x for x in u); top=sum(uu[-max(1,n//100):])/sum(uu)
    # wig-toets: dwarsspreiding in het verste derde / dichtste derde langs de as (strook ~ 1, wig >> 1 of << 1)
    uv=sorted(((p[0]-mx)*c+(p[1]-my)*s_, -(p[0]-mx)*s_+(p[1]-my)*c) for p in pts)
    k=n//3; sd=lambda L: (sum(v*v for v in L)/len(L))**0.5 if L else float('nan')
    wig=sd([v for _,v in uv[-k:]])/max(1e-300, sd([v for _,v in uv[:k]]))
    return (med/iqr if iqr>0 else float('nan')), top, wig
def sagitta(pts):
    """max afstand van de punten tot de koorde (eerste-laatste), gedeeld door de koordelengte."""
    x0,y0 = pts[0]; x1,y1 = pts[-1]; Ld = math.hypot(x1-x0, y1-y0)
    if Ld == 0: return float('nan')
    return max(abs((y1-y0)*x - (x1-x0)*y + x1*y0 - y1*x0) for x, y in pts) / Ld / Ld
pr("# Ronde 21 idee 1: kunnen separabele assen (phi(b), psi(a)) tegelijk de hyperbolen a^2-b^2=m en de p-lijnen a-b=p recht maken?")
pr("Stelling (schets). Rechte p-lijnen voor alle p betekent psi(b+p) = alpha(p) phi(b) + beta(p) voor alle b, p. Met p = 0 is phi affien in psi,")
pr("dus psi(b+p) = A(p) psi(b) + B(p): een Pexider/Cauchy-vergelijking waarvan de monotone oplossingen affien (psi(x) = cx+d) of exponentieel")
pr("(psi(x) = c e^{kx} + d) zijn [bekende theorie: Aczel]. Affiene assen laten de hyperbool een hyperbool; exponentiele assen maken a^2-b^2=m tot")
pr("y = exp(k sqrt(ln^2(x)/k^2 + m)), niet recht. Dus: geen separabele transformatie maakt beide families recht. Omgekeerd maakt alleen alpha = 2")
pr("de hyperbolen recht (ronde 19/20) en dan zijn de p-lijnen (b^2, (b+p)^2) = (x, x + 2p sqrt x + p^2) parabolisch gebogen. Hieronder de meting.")
for M0, N in ((10000, 1000), (1000, 1000), (100000, 1000)):
    V = venster(M0, N); W = V[-1][0]-V[0][0]
    pr(f"\n=== venster M={M0}, N={N} (m van {V[0][0]} tot {V[-1][0]}), strook = PCA-breedte van de m-ordening, kromming = gemiddelde relatieve sagitta van de p-lijnen (p<=13) binnen het venster")
    bs = {}
    for m, p, q in V:
        bs.setdefault(p, []).append((q-p)//2)
    rows = [p for p in sorted(bs) if len(bs[p]) >= 20][:6]
    pr(f"{'as-paar':<22}{'w strook':>12}{'|rho|':>10}{'w robuust':>11}{'var top1%':>10}{'wig':>8}{'kromming p-lijnen':>20}   p-rijen gebruikt: {rows}")
    pr("  (w robuust = mediaan dwarsafstand / interkwartielafstand langs de hoofdas; var top1% = aandeel van de 1 % verste punten in de variantie langs de as: dicht bij 1 = ontaard; wig = dwarsspreiding ver/dichtbij langs de as: strook ~ 1, wig >> 1 of << 1)")
    res = []
    fams = [(f"(b^{al:g}, a^{al:g})", (lambda al: (lambda b, a: (b**al, a**al)))(al)) for al in (1, 1.25, 1.5, 1.75, 1.9, 2, 2.1, 2.25, 2.5, 3)]
    bmax = max((q-p)//2 for m,p,q in V); amax = max((q+p)//2 for m,p,q in V)
    for k in (1.0/amax, 3.0/amax, 10.0/amax, 30.0/amax):
        fams.append((f"(e^kb, e^ka) k={k:.2e}", (lambda k: (lambda b, a: (math.exp(k*b), math.exp(k*a))))(k)))
    fams.append(("(ln b, ln a)", lambda b, a: (math.log(max(b,1)), math.log(a))))
    for naam, f in fams:
        pts = [f((q-p)//2, (q+p)//2) for m, p, q in V]
        w, r = band(pts)
        ks = []
        for p in rows:
            bl = sorted(bs[p]); lijn = [f(b, b+p) for b in bl]
            ks.append(sagitta(lijn))
        kr = sum(ks)/len(ks); wr, top, wig = robuust(pts)
        res.append((naam, w, r, kr, wr, top, wig))
        pr(f"{naam:<22}{w:>12.3e}{r:>10.6f}{wr:>11.3e}{top:>10.3f}{wig:>8.2f}{kr:>20.3e}")
    # Pareto
    ok = [t for t in res if t[5] < 0.5 and 0.33 < t[6] < 3]
    par = [t for t in ok if not any((u[4] <= t[4] and u[3] <= t[3] and (u[4] < t[4] or u[3] < t[3])) for u in ok)]
    pr("Pareto-front in (w robuust, kromming), alleen echte stroken (var top1% < 0,5 en 1/3 < wig < 3): " + '; '.join(f"{t[0]} w_rob={t[4]:.2e} k={t[3]:.2e}" for t in par))
    ont = [t[0] for t in res if t[5] >= 0.5]; wg = [f"{t[0]} (wig {t[6]:.1f})" for t in res if t[5] < 0.5 and not (0.33 < t[6] < 3)]
    pr("Ontaard (1 % verste punten >= 50 % van de variantie): " + (', '.join(ont) or '-'))
    pr("Wig in plaats van strook (stralen door de oorsprong, smal bij de top): " + (', '.join(wg) or '-'))
pr("\nConclusie: de exponentiele familie maakt de p-lijnen exact recht (stralen y = e^{kp} x door de oorsprong) en haalt bij middelgrote k een w zo klein als (b^2, a^2),")
pr("maar dat is een wig (smal bij de top, waar de grote p zitten) en bij grote k een ontaarding (enkele verste punten dragen alle variantie), geen strook met evenwijdige randen;")
pr("alpha = 2 is de enige echte strook en heeft parabolische p-lijnen. Er is geen gemeenschappelijk optimum: precies wat de stelling eist.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r21_01.txt', 'w').write('\n'.join(out) + '\n')
