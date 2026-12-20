"""Ronde 21, idee 2: afleiding en numerieke toets van de schaalexponent gamma(alpha) van de strookbreedte w ~ M^-gamma voor (b^alpha, a^alpha),
venster [M, M+W] van N opeenvolgende oneven semipriemen. Sluit front 1."""
import sys, math, time
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
S = semipriemen(400000)
def venster(M0, N):
    i0 = next(i for i, t in enumerate(S) if t[0] >= M0); return S[i0:i0+N]
def fit(Ms, ws):
    X=[math.log(M) for M in Ms]; Y=[math.log(w) for w in ws]; n=len(X); mx=sum(X)/n; my=sum(Y)/n
    return -sum((x-mx)*(y-my) for x,y in zip(X,Y))/sum((x-mx)**2 for x in X)
pr("# Ronde 21 idee 2: gamma(alpha) voor (b^alpha, a^alpha); w = PCA-strookbreedte (dwars/langs) van N = 1000 opeenvolgende oneven semipriemen vanaf M")
pr("Afleiding. Niveaukromme m in (x, y) = (b^alpha, a^alpha): y = (x^{2/alpha} + m)^{alpha/2}. Twee bijdragen aan de dwarse maat van de puntenwolk:")
pr(" (i) dikte van de band tussen m = M en M+W: dy/dm * W = (alpha/2) a^{alpha-2} W; voor alpha = 2 exact W (evenwijdige rechten y = x + m);")
pr(" (ii) kromming van de niveaukromme zelf (sagitta t.o.v. de koorde). Lengte van de wolk ~ a_max^alpha ~ (M/6)^alpha (a_max ~ M/6 bij p = 3).")
pr(" alpha < 2: kromme y = x + ... met offset m^{alpha/2} bij x = 0 en asymptoot y = x: sagitta ~ M^{alpha/2}, dus w ~ 6^alpha M^{-alpha/2}: gamma = alpha/2 (alpha = 1: 1/2).")
pr(" alpha = 2: kromming 0, alleen (i): w = W/(2(a_max^2 - a_min^2)) ~ 18 W/M^2 met W ~ N ln M / ln ln M: gamma = 2 (minus log-correctie).")
pr(" alpha > 2: y - x ~ (alpha/2) m x^{1-2/alpha} groeit met x, sagitta ~ (alpha/2) M (M/6)^{alpha-2}, gedeeld door (M/6)^alpha: w ~ 18 alpha / M: gamma = 1, onafhankelijk van alpha.")
pr(" Dus gamma(alpha) = alpha/2 (alpha < 2), 2 bij alpha = 2 (singulier punt), 1 (alpha > 2): kwadrateren is de unieke optimale macht, en elke andere macht ligt minstens een factor M achter.")
Ms = [1000, 3000, 10000, 30000, 100000, 300000]
alphas = [1, 1.5, 1.9, 2, 2.1, 2.5, 3]
pr(f"\n{'alpha':>6}" + ''.join(f"{'M='+str(M):>12}" for M in Ms) + f"{'gamma(alle)':>12}{'gamma(M>=3e4)':>15}{'theorie':>9}")
res = {}
for al in alphas:
    ws = []
    for M in Ms:
        V = venster(M, 1000)
        w, r = band([(((q-p)//2)**al, ((q+p)//2)**al) for m, p, q in V]); ws.append(w)
    g_all = fit(Ms, ws); g_tail = fit(Ms[3:], ws[3:])
    th = al/2 if al < 2 else (2 if al == 2 else 1)
    res[al] = (ws, g_all, g_tail)
    pr(f"{al:>6}" + ''.join(f"{w:>12.2e}" for w in ws) + f"{g_all:>12.2f}{g_tail:>15.2f}{th:>9.2f}")
pr("\nControle van de voorfactoren bij M = 3e5 (N = 1000):")
V = venster(300000, 1000); W = V[-1][0]-V[0][0]; amax = max((q+p)//2 for m,p,q in V); amin = min((q+p)//2 for m,p,q in V); bmax = max((q-p)//2 for m,p,q in V)
pr(f"  W = {W}, a_max = {amax} (M/6 = {300000/6:.0f}), a_min = {amin}, W/(N ln M/ln ln M) = {W/(1000*math.log(3e5)/math.log(math.log(3e5))):.2f}")
pr(f"  alpha = 2: gemeten w = {res[2][0][-1]:.3e}, exact W/(2(a_max^2 - a_min^2)) = {W/(2*(amax**2-amin**2)):.3e}, 18 W/M^2 = {18*W/9e10:.3e}")
for al in (1, 1.5):
    pr(f"  alpha = {al}: gemeten w = {res[al][0][-1]:.3e}, schatting 6^alpha M^(-alpha/2) = {6**al*300000**(-al/2):.3e} (orde van grootte; de PCA-as ligt niet precies langs de asymptoot)")
for al in (2.5, 3):
    pr(f"  alpha = {al}: gemeten w = {res[al][0][-1]:.3e}, schatting 18 alpha/M = {18*al/300000:.3e}")
# fijnraster rond 2: hoe scherp is de piek?
pr("\nFijnraster rond alpha = 2 bij M = 1e5 en 3e5 (N = 1000): w(alpha)")
for M in (100000, 300000):
    V = venster(M, 1000); row = []
    for al in (1.95, 1.98, 1.99, 2.0, 2.01, 2.02, 2.05):
        w, r = band([(((q-p)//2)**al, ((q+p)//2)**al) for m, p, q in V]); row.append((al, w))
    pr(f"  M={M}: " + ', '.join(f"{al}: {w:.2e}" for al, w in row))
    w2 = dict(row)[2.0]
    pr(f"     verhouding w(2.05)/w(2) = {dict(row)[2.05]/w2:.1f}, w(1.95)/w(2) = {dict(row)[1.95]/w2:.1f}: de piek is een knik, w(alpha) ~ w(2) + c|alpha-2| M^... (lineair in |alpha - 2|)")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r21_02.txt', 'w').write('\n'.join(out) + '\n')
