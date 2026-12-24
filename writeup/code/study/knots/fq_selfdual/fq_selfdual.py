# F_q[t] twin of the self-dual point: prime degree n comparable to the modulus degree d.
# Exact E_g[S_g(n) S_g(n')] over all monic squarefree g of degree d (S_g(n) = sum over irreducible f of degree n of (f/g)),
# versus the USp(2G) model with the exact arithmetic terms (trivial zero, prime powers) kept per g:
#   n S_g(n) = - q^{n/2} T_g(n) - e_g - c_g(n),  T_g(n) = q^{-n/2} sum over the 2G nontrivial inverse roots of alpha^n,
#   G = floor((d-1)/2), e_g = 1 if d even (trivial zero alpha = 1) else 0, c_g(n) = sum_{m | n, m >= 2} (n/m) sum_{deg P = n/m} (P/g)^m.
# RMT: T_g(n) -> tr U^n for Haar U in USp(2G), independent of g; moments of USp(2G) from the Weyl integral on a grid (G <= 3).
import sys, math, itertools, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); dlist = [int(x) for x in sys.argv[2].split(',')]; nlist = [int(x) for x in sys.argv[3].split(',')]; NG = int(sys.argv[4]) if len(sys.argv) > 4 else 160
irr = {n: irreducibles(n, q) for n in range(1, max(nlist) + 1)}
def usp_moments(G, ns):
    """E[tr U^n], E[tr U^n tr U^n'] for Haar USp(2G) by the Weyl integral on a grid of NG^G points."""
    th = (np.arange(NG) + 0.5) * math.pi / NG
    grids = np.meshgrid(*([th] * G), indexing='ij'); dens = np.ones_like(grids[0])
    for i in range(G):
        dens = dens * np.sin(grids[i]) ** 2
        for j in range(i + 1, G): dens = dens * (np.cos(grids[i]) - np.cos(grids[j])) ** 2
    dens /= dens.sum(); tr = {n: sum(2 * np.cos(n * g) for g in grids) for n in ns}
    m1 = {n: (tr[n] * dens).sum() for n in ns}; m2 = {(n, m): (tr[n] * tr[m] * dens).sum() for n in ns for m in ns}
    return m1, m2
print('q = %d; degrees d = %s; prime degrees n = %s; Weyl grid %d^G' % (q, dlist, nlist, NG))
print('%3s %3s %3s %3s %6s | %9s %9s %9s | %9s %9s | %8s %8s' % ('d', 'G', 'n', "n'", '#g', 'exact', 'RMT', 'excess', 'mean ex', 'mean RMT', 'diag', 'ex/diag'))
for d in dlist:
    G = (d - 1) // 2; e = 1 if d % 2 == 0 else 0
    gs = list(squarefree_monics(d, q)); ng = len(gs)
    S = {}; C = {}
    for n in nlist:
        Sn = np.zeros(ng); Cn = np.zeros(ng)
        for gi, g in enumerate(gs):
            Sn[gi] = sum(jacobi(f, g, q) for f in irr[n])
            c = 0
            for m in range(2, n + 1):
                if n % m == 0:
                    for P in irr[n // m]:
                        j = jacobi(P, g, q); c += (n // m) * (j ** m)
            Cn[gi] = c
        S[n] = Sn; C[n] = Cn
    m1, m2 = usp_moments(G, nlist) if G >= 1 else ({n: 0.0 for n in nlist}, {(n, m): 0.0 for n in nlist for m in nlist})
    for n in nlist:
        for n2 in nlist:
            if n2 < n: continue
            ex = (S[n] * S[n2]).mean(); a = e + C[n]; b = e + C[n2]
            # n S = -(q^{n/2} T + a): E[S S'] = (1/(n n')) [ q^{(n+n')/2} E[T T'] + q^{n/2} E[T] E_g[b] + q^{n'/2} E[T'] E_g[a] + E_g[a b] ]
            rmt = (q ** ((n + n2) / 2) * m2[(n, n2)] + q ** (n / 2) * m1[n] * b.mean() + q ** (n2 / 2) * m1[n2] * a.mean() + (a * b).mean()) / (n * n2)
            mean_ex = S[n].mean(); mean_rmt = -(q ** (n / 2) * m1[n] + a.mean()) / n
            diag = len(irr[n]) if n == n2 else 0.0
            print('%3d %3d %3d %3d %6d | %9.4f %9.4f %+9.4f | %9.4f %9.4f | %8.1f %8.4f' % (d, G, n, n2, ng, ex, rmt, ex - rmt, mean_ex, mean_rmt, diag, ex / diag if diag else float('nan')), flush=True)
