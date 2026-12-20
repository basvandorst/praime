"""Ronde 19, idee 2: ordening en venster. Welke ordening/venster van N stippen geeft in (b,a) en (b^2,a^2) de smalste strook
en de rechtste polylijn (gemiddelde draaihoek per stap)?"""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
D = veld(); S = semipriemen(300000)
def ab(m, p, q): return ((p+q)//2, (q-p)//2)
def sq(pts): return [(b*b, a*a) for a, b in pts]
def draai(pts):
    """gemiddelde absolute draaihoek (rad) per stap van de polylijn; 0 = recht, pi = volledig terug."""
    tot = 0; n = 0
    for i in range(1, len(pts)-1):
        (x0,y0),(x1,y1),(x2,y2) = pts[i-1], pts[i], pts[i+1]
        a1 = math.atan2(y1-y0, x1-x0); a2 = math.atan2(y2-y1, x2-x1); d = abs(a2-a1)
        if d > math.pi: d = 2*math.pi - d
        tot += d; n += 1
    return tot/n if n else float('nan')
def rapport(naam, pts, extra=''):
    w1, r1 = band(pts); w2, r2 = band(sq(pts)); d1 = draai(pts); d2 = draai(sq(pts))
    pr(f"  {naam:<46} N={len(pts):>5}  (b,a): w={w1:.5f} rho={r1:.5f} draai={d1:.3f}   (b^2,a^2): w={w2:.5f} rho={r2:.6f} draai={d2:.3f}{extra}")

pr("=== A. Venster op m in (b^2,a^2): y - x = m in [M, M+W] -> strook met breedte W/sqrt2 en lengte sqrt2 (a_max^2 - a_min^2): w = W/(2(a_max^2 - a_min^2));")
pr("    met a_max ~ (M+W)/6 (kolom p = 3) wordt dat ~ 18W/(M+W)^2, voor de eerste N (W = M): 18/M ... maar in een venster hoeft 3*q niet voor te komen, dus a_max kan kleiner zijn")
pr("    (planclaim '36W/M^2' is een factor 2 te groot)")
for N in (100, 1000, 10000):
    sub = S[:N]; M = sub[-1][0]; pts = [ab(*t) for t in sub]
    rapport(f"eerste {N} op m (M={M})", pts, f"   18/M={18/M:.5f}")
    for M0 in (1000, 10000, 100000):
        i0 = next(i for i, t in enumerate(S) if t[0] >= M0)
        if i0 + N > len(S): continue
        sub = S[i0:i0+N]; W = sub[-1][0] - sub[0][0]; pts = [ab(*t) for t in sub]
        amax = max(a for a,b in pts); amin = min(a for a,b in pts)
        rapport(f"venster {N} vanaf M={M0} (W={W})", pts, f"   18W/M^2={18*W/(M0+W/2)**2:.5f}  exact W/(2(a_max^2-a_min^2))={W/(2*(amax*amax-amin*amin)):.5f}")

pr("\n=== B. Andere ordeningen met N stippen (veld 13861, priemen < 1000)")
Dm = sorted(D, key=lambda r: r[2])
for N in (100, 1000):
    pr(f"-- N = {N}")
    rapport("volgorde m", [(r[0], r[1]) for r in Dm[:N]])
    # theta-sortering: meest gebalanceerd eerst (kleinste b/a)
    Dt = sorted(D, key=lambda r: r[1]/r[0]); rapport("gesorteerd op theta (meest gebalanceerd eerst)", [(r[0], r[1]) for r in Dt[:N]])
    mid = len(Dt)//2; rapport("theta-venster middenin", [(r[0], r[1]) for r in Dt[mid:mid+N]])
    # p-rijen: rij voor rij (p vast, q oplopend)
    Dp = sorted(D, key=lambda r: (r[3], r[4])); rapport("p-rijen (p vast, q oplopend), eerste N", [(r[0], r[1]) for r in Dp[:N]])
    # een enkele rij p=3 (168 stippen) of kolom
    rij3 = [(r[0], r[1]) for r in Dp if r[3] == 3][:N]; rapport("alleen rij p = 3", rij3)
    Dk = sorted(D, key=lambda r: (r[0], r[1])); rapport("kolommen (a oplopend, b oplopend), eerste N", [(r[0], r[1]) for r in Dk[:N]])
    kol = [(r[0], r[1]) for r in Dk if r[0] == 420][:N]; rapport("alleen kolom a = 420", kol)
    # q-rijen
    Dq = sorted(D, key=lambda r: (r[4], r[3])); rapport("q-rijen (q vast, p oplopend), eerste N", [(r[0], r[1]) for r in Dq[:N]])
    # gretig buurpad vanaf (4,1) in (b,a)
    if N <= 1000:
        rest = set((r[0], r[1]) for r in Dm[:3*N]); cur = (4, 1); path = [cur]; rest.discard(cur)
        while len(path) < N and rest:
            cur = min(rest, key=lambda t: (t[0]-cur[0])**2 + (t[1]-cur[1])**2); rest.discard(cur); path.append(cur)
        rapport("gretig dichtstbijzijnde-buur (uit eerste 3N op m)", path)
    # hyperbool-ordening: op m maar binnen smalle d-band (d = a - ceil sqrt m <= 1): bijna-kwadraten
    Dd = [r for r in Dm if r[0] - math.isqrt(r[2]) - (0 if math.isqrt(r[2])**2 == r[2] else 1) <= 1][:N]
    rapport("op m, alleen d <= 1 (bijna gebalanceerd)", [(r[0], r[1]) for r in Dd])
pr("\n=== C. Puzzelrijen (7) in vier ordeningen")
P7 = [ab(*t) for t in S if t[0] in RIJEN_M]
rapport("puzzel op m", P7); rapport("puzzel op theta", sorted(P7, key=lambda t: t[1]/t[0])); rapport("puzzel op a", sorted(P7)); rapport("puzzel op b", sorted(P7, key=lambda t: (t[1], t[0])))
pr("\n=== D. Draaihoek van de m-volgorde als functie van N (alle oneven semipriemen, (b,a) en (b^2,a^2))")
for N in (100, 300, 1000, 3000, 10000, 30000):
    pts = [ab(*t) for t in S[:N]]
    pr(f"  N={N:>6}: draai (b,a) {draai(pts):.3f} rad = {math.degrees(draai(pts)):.0f} gr,  (b^2,a^2) {draai(sq(pts)):.3f} rad = {math.degrees(draai(sq(pts))):.0f} gr;  willekeurige volgorde ter vergelijking: {draai(sorted(pts, key=lambda t: hash(t))):.3f}")
pr(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r19_02.txt', 'w').write('\n'.join(out) + '\n')
