# Model A experiment: positivity bootstrap for one window (class) of F_2[t] from a subset Q of Fourier coefficients.
import sys, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/c3')
from lib import GA
from scipy.optimize import linprog
def setup(n, m):
    q = 2; ga = GA(q, m); N = ga.N
    F = ga.psi(n)[n]                      # Psi_n by class: sum over prime powers of degree n of Lambda, no enumeration
    gens = [j for j in range(1, m+1, 2)]; orders = []
    for j in gens:
        e = 0
        while j * 2**e <= m: e += 1
        orders.append(2**e)
    assert np.prod(orders) == N
    elems = np.array([0]); exps = np.zeros((1, len(gens)), dtype=np.int64)
    for gi, (j, o) in enumerate(zip(gens, orders)):
        g = 2**(j-1); cur = elems.copy(); E = exps.copy(); allE = [E]; allel = [cur]
        for t in range(1, o):
            cur = ga.T[cur, g]; E2 = E.copy(); E2[:, gi] = t; allE.append(E2); allel.append(cur)
        elems = np.concatenate(allel); exps = np.concatenate(allE)
    assert len(set(elems.tolist())) == N
    ex = np.zeros((N, len(gens)), dtype=np.int64); ex[elems] = exps       # exponent vector of each class index
    R = np.zeros((N, len(gens)), dtype=np.int64); r = np.arange(N)
    for gi, o in enumerate(orders): R[:, gi] = r % o; r //= o
    phase = (R[:, None, :] * ex[None, :, :] / np.array(orders)[None, None, :]).sum(axis=2) if N <= 1024 else None
    if phase is None:
        phase = np.zeros((N, N))
        for gi, o in enumerate(orders): phase += np.outer(R[:, gi], ex[:, gi]) / o
    C = np.exp(2j*np.pi*phase)            # C[chi, class]
    # conjugate index
    Rc = (-R) % np.array(orders); conj = np.zeros(N, dtype=np.int64); mult = 1
    for gi, o in enumerate(orders): conj += Rc[:, gi]*mult; mult *= o
    return dict(n=n, m=m, N=N, F=F, C=C, conj=conj, T=ga.T)
def bounds(S, Q, targets, weil=True):
    """Q: boolean over characters (closed under conj). returns list of (min,max) of F(c)."""
    n, m, N, F, C, conj = S['n'], S['m'], S['N'], S['F'], S['C'], S['conj']
    rep = np.arange(N) <= conj            # one of each conjugate pair
    isreal = np.arange(N) == conj
    q_idx = np.nonzero(Q & rep)[0]
    Aeq = np.vstack([C[q_idx].real, C[q_idx[~isreal[q_idx]]].imag]); beq = Aeq @ F
    Aub = bub = None
    if weil:
        o_idx = np.nonzero(~Q & rep)[0]
        if len(o_idx):
            B = (m-1) * 2**(n/2)
            A = np.vstack([C[o_idx].real, C[o_idx[~isreal[o_idx]]].imag]); Aub = np.vstack([A, -A]); bub = np.full(len(Aub), B)
    out = []
    for c in targets:
        v = []
        for sgn in (1, -1):
            obj = np.zeros(N); obj[c] = sgn
            res = linprog(obj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
            v.append(sgn*res.fun if res.status == 0 else np.nan)
        out.append((v[0], v[1]))
    return out
def randomQ(S, f, rng):
    N, conj = S['N'], S['conj']; Q = np.zeros(N, bool); Q[0] = True
    order = rng.permutation(N)
    for i in order:
        if Q.sum() >= f*N: break
        Q[i] = True; Q[conj[i]] = True
    return Q
