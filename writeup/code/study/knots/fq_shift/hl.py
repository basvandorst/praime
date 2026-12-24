# Hardy-Littlewood (F_q[t]) prediction of the square-residue own term at d = n.
# Candidates r = c h^2, deg r < n, h monic deg <= J = (n-1)//2, c in F_q^*: per class of c (square / non-square) n_cl = (q^{J+1}-1)/2.
# Density of irreducibles among g + c h^2: dens_cl(g) = (I_n/q^n) prod_{Q irr, deg Q <= L, Q !| g} (1 - (1 + chi_Q(-g) chi2(c)^{deg Q})/|Q|) / (1 - 1/|Q|)
# (h equidistributed mod Q for deg Q <= J: exact; L = J, J+1, J+2 shown).
# own_pred = E_g[ (sum_cl s_cl n_cl dens_cl)^2 - sum_cl n_cl dens_cl^2 ] / I,  s_cl = chi2(c)^n;  EN_pred = E_g[sum_cl n_cl dens_cl].
import sys, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic')
from fqvar import jacobi, irreducibles, squarefree_monics, pmod, chi2, trim
q = int(sys.argv[1]); n = int(sys.argv[2]); Lmax = int(sys.argv[3]) if len(sys.argv) > 3 else None
J = (n - 1) // 2
I = len(irreducibles(n, q)); ncl = (q ** (J + 1) - 1) // 2
Lmax = Lmax if Lmax is not None else J + 2
Qs = {L: [Q for e in range(1, L + 1) for Q in irreducibles(e, q)] for L in range(J, Lmax + 1)}
gs = list(squarefree_monics(n, q)); ng = len(gs)
res = {}
for L in range(J, Lmax + 1):
    own = 0.0; EN = 0.0; EB = 0.0
    for g in gs:
        mg = trim([(-x) % q for x in g])
        dens = {+1: I / q ** n, -1: I / q ** n}
        for Q in Qs[L]:
            e = len(Q) - 1; aQ = q ** e
            if pmod(g, Q, q) == (): continue
            chi = jacobi(mg, Q, q)
            for s in (+1, -1):
                rho = 1 + chi * (s ** e)
                dens[s] *= (1 - rho / aQ) / (1 - 1 / aQ)
        sgn = {+1: 1, -1: (-1) ** n}
        Bbar = sum(sgn[s] * ncl * dens[s] for s in (+1, -1))
        Nbar = sum(ncl * dens[s] for s in (+1, -1))
        own += Bbar ** 2 - sum(ncl * dens[s] ** 2 for s in (+1, -1))
        EN += Nbar; EB += Bbar
    res[L] = dict(own_pred=own / ng / I, EN_pred=EN / ng, EB_pred=EB / ng)
    print(json.dumps(dict(q=q, n=n, L=L, **res[L])))
