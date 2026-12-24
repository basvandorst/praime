# kappa4 exact vs USp model (exact a_g, Rains/Weyl moments), both with means, per I^2; and Wick-propagated pair excess.
import sys, pickle, math, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
def weyl(G, nn, NG):
    th = (np.arange(NG) + 0.5) * math.pi / NG; gr = np.meshgrid(*([th] * G), indexing='ij'); dens = np.ones_like(gr[0])
    for i in range(G):
        dens = dens * np.sin(gr[i]) ** 2
        for j in range(i + 1, G): dens = dens * (np.cos(gr[i]) - np.cos(gr[j])) ** 2
    dens /= dens.sum(); T = sum(2 * np.cos(nn * g) for g in gr); return [(T ** k * dens).sum() for k in (1, 2, 3, 4)]
def cum4(m1, m2, m3, m4): return m4 - 4 * m3 * m1 - 3 * m2 ** 2 + 12 * m2 * m1 ** 2 - 6 * m1 ** 4
print('q n d | k4_exact/I^2  k4_USp/I^2  diff | pair excess/I  Wick 6*E2*dE2/I^2 | exact-USp 4th /I^2')
for q, n, d in [(3,3,3),(3,5,5),(3,7,7),(5,3,3),(5,5,5),(3,3,6),(3,5,10),(5,3,6)]:
    irr = {m: irreducibles(m, q) for m in range(1, n + 1)}; I = len(irr[n])
    V = pickle.load(open('S_q%d_n%d_d%d.pkl' % (q, n, d), 'rb')); gs = list(squarefree_monics(d, q)); ng = len(gs)
    S = np.array([sum(v) for v in V], float); G = (d - 1) // 2; e = 1 if d % 2 == 0 else 0
    c = np.zeros(ng)
    for gi, g in enumerate(gs):
        for m in range(2, n + 1):
            if n % m == 0:
                for P in irr[n // m]: c[gi] += (n // m) * (jacobi(P, g, q) ** m)
    a = e + c; ET1, ET2, ET3, ET4 = weyl(G, n, {1: 2000, 2: 300, 3: 80, 4: 36}[G])
    s = q ** (n / 2)
    # S = -(s T + a)/n, T independent of a (model)
    m1 = -(s * ET1 + a.mean()) / n
    m2 = (s * s * ET2 + 2 * s * ET1 * a.mean() + (a * a).mean()) / n ** 2
    m3 = -(s ** 3 * ET3 + 3 * s * s * ET2 * a.mean() + 3 * s * ET1 * (a * a).mean() + (a ** 3).mean()) / n ** 3
    m4 = (s ** 4 * ET4 + 4 * s ** 3 * ET3 * a.mean() + 6 * s * s * ET2 * (a * a).mean() + 4 * s * ET1 * (a ** 3).mean() + (a ** 4).mean()) / n ** 4
    e1, e2, e3, e4 = [(S ** k).mean() for k in (1, 2, 3, 4)]
    kx = cum4(e1, e2, e3, e4) / I ** 2; ku = cum4(m1, m2, m3, m4) / I ** 2
    print('%d %d %2d | %+.4f %+.4f %+.4f | %+.4f %+.4f | %+.4f' % (q, n, d, kx, ku, kx - ku, (e2 - m2) / I, 6 * m2 * (e2 - m2) / I ** 2, (e4 - m4) / I ** 2))
