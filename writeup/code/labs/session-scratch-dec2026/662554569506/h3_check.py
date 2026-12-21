import sys; sys.path.insert(0, '/home/bas/siqs')
import mpmath as mp
from connes_h3 import build_operators_fast
def run(c, N):
    a, om, psi, Ac, QW = build_operators_fast(c, N=N, dps=65)
    mu, U = mp.eigh(Ac); lam, V = mp.eigh(QW)
    M = 200; xs = [a*mp.mpf(i)/(M+1) for i in range(1, M+1)]; isa = 1/mp.sqrt(a)
    ev = lambda vec: [sum(vec[j]*mp.cos(om[j]*x) for j in range(N))*isa for x in xs]
    u1 = ev([U[j,0] for j in range(N)]); u1 = [-v for v in u1] if u1[0] < 0 else u1
    u2 = ev([U[j,1] for j in range(N)]); u2 = [-v for v in u2] if u2[0] < 0 else u2
    nodes = [i for i in range(M-1) if u2[i]*u2[i+1] <= 0]
    g = [mp.cosh(xs[i]/2)/u1[i] for i in range(M)]
    k0 = nodes[0]; margin = min(g[k0+1:]) - max(g[:k0+1])
    # resolvent-kernel positiviteit met shift relatief t.o.v. lam1
    xc = [a*mp.mpf(i)/13 for i in range(1, 13)]
    Phi = mp.matrix([[mp.cos(om[j]*x)*isa for j in range(N)] for x in xc]); PV = Phi*V
    def minK(s):
        inv = [1/(lam[k]+s) for k in range(N)]
        return min(sum(PV[r1,k]*PV[r2,k]*inv[k] for k in range(N)) for r1 in range(12) for r2 in range(r1,12))
    print(f"c={c:5} N={N}: lam1={mp.nstr(lam[0],4)} lam2={mp.nstr(lam[1],4)} mu3={mp.nstr(mu[2],4)} | nodes(u2)={len(nodes)} "
          f"single-cross margin={mp.nstr(margin,4)} | minK(s=lam1/1e3)={mp.nstr(minK(lam[0]/1000),3)} "
          f"minK(s=sqrt(lam1*lam2))={mp.nstr(minK(mp.sqrt(lam[0]*lam[1])),3)} minK(s=10*lam2)={mp.nstr(minK(10*lam[1]),3)}")
for c, N in [(3.5, 34), (3.5, 48), (5.5, 36), (5.5, 48), (11.5, 48), (11.5, 56)]:
    run(c, N)
