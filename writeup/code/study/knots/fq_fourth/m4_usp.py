# USp(2G) model for the fourth moment with exact arithmetic terms per g: n S_g = -(q^{n/2} T_g + e_g + c_g), T ~ tr U^n, n >= 2G: E T^2 = 2G, E T^4 = 12 G^2 - 6 G (i.i.d. conjugate pairs), odd moments 0.
import sys, pickle, os, math, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); n = int(sys.argv[2]); ds = [int(x) for x in sys.argv[3].split(',')]
irr = {m: irreducibles(m, q) for m in range(1, n + 1)}; I = len(irr[n])
def weyl(G, nn, NG):
    th = (np.arange(NG) + 0.5) * math.pi / NG; gr = np.meshgrid(*([th] * G), indexing='ij'); dens = np.ones_like(gr[0])
    for i in range(G):
        dens = dens * np.sin(gr[i]) ** 2
        for j in range(i + 1, G): dens = dens * (np.cos(gr[i]) - np.cos(gr[j])) ** 2
    dens /= dens.sum(); T = sum(2 * np.cos(nn * g) for g in gr)
    return [(T ** k * dens).sum() for k in (1, 2, 3, 4)]
for d in ds:
    V = pickle.load(open('S_q%d_n%d_d%d.pkl' % (q, n, d), 'rb')); gs = list(squarefree_monics(d, q)); ng = len(gs)
    G = (d - 1) // 2; e = 1 if d % 2 == 0 else 0
    S = np.array([sum(v) for v in V], float)
    c = np.zeros(ng)
    for gi, g in enumerate(gs):
        for m in range(2, n + 1):
            if n % m == 0:
                for P in irr[n // m]: c[gi] += (n // m) * (jacobi(P, g, q) ** m)
    a = e + c
    mom = weyl(G, n, {1: 2000, 2: 300, 3: 80}[G]) if G >= 1 else [0, 0, 0, 0]
    iid = [0, 2 * G, 0, 12 * G * G - 6 * G]
    ET1, ET2, ET3, ET4 = mom
    ES4 = (q ** (2 * n) * ET4 + 6 * q ** n * ET2 * (a * a).mean() + (a ** 4).mean() - 4 * q ** (1.5 * n) * ET3 * a.mean() - 4 * q ** (n / 2) * ET1 * (a ** 3).mean()) / n ** 4
    ES2 = (q ** n * ET2 + 2 * q ** (n / 2) * ET1 * a.mean() + (a * a).mean()) / n ** 2
    ex4 = (S ** 4).mean(); ex2 = (S ** 2).mean()
    print('q=%d n=%d d=%d G=%d | Weyl E[T^k]=%s iid=%s (n>=2G: %s) | E[S^2]: exact %.3f USp %.3f | E[S^4]: exact %.1f USp %.1f Gauss(3 exact^2) %.1f | (exact-USp)/I^2 = %+.4f per g; kurt exact %.3f USp %.3f' % (q, n, d, G, np.round(mom, 3), iid, n >= 2 * G, ex2, ES2, ex4, ES4, 3 * ex2 ** 2, (ex4 - ES4) / I ** 2, ex4 / ex2 ** 2, ES4 / ES2 ** 2), flush=True)
