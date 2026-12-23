"""Loop 4: which sets have the finite-population variance at the top conductor degree 2n-1?  q = 3, n = 5.
R_top(S) = E_{2n-1}(S) / [m(N0-m)/(N0-1) * #g]  with E_d(S) = sum_{g sqfree deg d} S_g(S)^2  (for d > n the random baseline has no mean term).
Also R at d = n+1 (6) and the genus-0 value E_1(S)/#g.
Sets tested:
  A. factorization types of degree 5 (multiset of degrees of irreducible factors, repeats allowed): each type alone, and some unions.
  B. sieve flow S_k (no factor of degree <= k), k = 0, 1, 2.
  C. congruence sets: f with f(0) = c (c in F_q), f with given value pattern (f(0), f(1)), f = r mod t^2 ...; of various sizes.
  D. random sets of size 48 (10 samples): mean and sd of R_top.
  E. the irreducibles with one element swapped for a random reducible f (10 samples).
PREDICTION (written before the run): R_top = 1.000 exactly for every set in A (and their unions), including the irreducibles; R_top != 1 for B (k < 2),
C, D (fluctuating around 1 with sd ~ sqrt(2/#g_eff)), E.
"""
import sys, itertools, numpy as np
from collections import defaultdict
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
import fqvar
q, n = 3, 5
F = list(monics(n, q)); N0 = len(F); idx = {f: i for i, f in enumerate(F)}
rng = np.random.default_rng(5)

# factorization type of each f: via divisibility by irreducibles (jacobi == 0 <=> g | f), with multiplicity by repeated division if fqvar has polydiv
irr = {d: list(irreducibles(d, q)) for d in range(1, n + 1)}
def pdiv(a, b):
    """quotient of a by monic b (ascending coefficients), remainder must be zero."""
    a = list(a); db = len(b) - 1; quo = [0] * (len(a) - db)
    for k in range(len(a) - 1, db - 1, -1):
        c = a[k] % q
        if c:
            quo[k - db] = c
            for i, bi in enumerate(b): a[k - db + i] = (a[k - db + i] - c * bi) % q
    assert not any(x % q for x in a[:db]), 'not divisible'
    return tuple(quo)

def ftype(f):
    divs = []; rem = f
    for d in range(1, n + 1):
        for g in irr[d]:
            while len(rem) - 1 >= d and not fqvar.pmod(rem, g, q):
                divs.append(d); rem = pdiv(rem, g)
                if sum(divs) == n: return tuple(sorted(divs))
    return tuple(sorted(divs))

types = defaultdict(list)
for f in F: types[ftype(f)].append(idx[f])
print('factorization types and sizes:', {k: len(v) for k, v in sorted(types.items())}, '  total', sum(len(v) for v in types.values()), flush=True)

def Jmat(d):
    gs = list(squarefree_monics(d, q)); J = np.empty((len(gs), N0), dtype=np.int8)
    for i, g in enumerate(gs):
        for j, f in enumerate(F): J[i, j] = jacobi(f, g, q)
    return J
J1 = Jmat(1); J6 = Jmat(6); J9 = Jmat(2 * n - 1)
print('matrices ready: %d x %d (d = 9)' % J9.shape, flush=True)

A9 = np.abs(J9).astype(np.float64); A6 = np.abs(J6).astype(np.float64)
def stats(x):
    m = x.sum(); fp = (N0 - m) / (N0 - 1)                      # finite-population value of sum S_g^2 / sum m_g for a random m-subset
    S9 = J9.astype(np.float64) @ x; S6 = J6.astype(np.float64) @ x; S1 = J1.astype(np.float64) @ x
    m9 = A9 @ x; m6 = A6 @ x                                   # m_g = #{f in S coprime to g}
    return (S9 @ S9) / (m9.sum() * fp), (S6 @ S6) / (m6.sum() * fp), (S1 @ S1) / J1.shape[0] / m

def show(label, x):
    r9, r6, e1 = stats(x)
    print('%-52s |S| = %4d   Rp(d=9) = %8.5f   Rp(d=6) = %8.4f   genus-0 E_1/#g/|S| = %7.4f' % (label, int(x.sum()), r9, r6, e1), flush=True)

def ind(ids):
    x = np.zeros(N0); x[list(ids)] = 1; return x

print('--- A. factorization types')
for k, v in sorted(types.items()): show('type %s' % (k,), ind(v))
show('union (1,4)+(2,3)', ind(types[(1, 4)] + types[(2, 3)]))
show('union of types with distinct degrees (1,4),(2,3),(5)', ind(types[(1, 4)] + types[(2, 3)] + types[(5,)]))
show('type (1,1,3): is it squarefree-only? (both t,t+1.. distinct)', ind(types[(1, 1, 3)]))
print('--- B. sieve flow')
for k in range(1, 3):
    ids = [i for t, v in types.items() for i in v if all(dd > k for dd in t)]
    show('S_%d (no factor of degree <= %d)' % (k, k), ind(ids))
print('--- C. congruence sets')
for c in range(q):
    show('f(0) = %d' % c, ind([i for i, f in enumerate(F) if f[0] == c]))
show('f(0) != 0 and f(1) != 0 (no root at 0, 1)', ind([i for i, f in enumerate(F) if jacobi(f, irr[1][0], q) != 0 and jacobi(f, irr[1][1], q) != 0]))
print('--- D. random sets of size 48')
rs = [stats(ind(rng.choice(N0, 48, replace=False)))[0] for _ in range(40)]
print('random: R_top mean %.4f sd %.4f min %.4f max %.4f' % (np.mean(rs), np.std(rs), min(rs), max(rs)))
print('--- E. irreducibles with one swap')
irr_ids = types[(5,)]; red = [i for i in range(N0) if i not in set(irr_ids)]
rs = []
for _ in range(10):
    ids = list(irr_ids); ids[rng.integers(len(ids))] = int(rng.choice(red)); rs.append(stats(ind(ids))[0])
print('one swap: R_top mean %.4f sd %.4f min %.4f max %.4f' % (np.mean(rs), np.std(rs), min(rs), max(rs)))
