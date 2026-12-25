# Independent check (plain Python, no numpy, no BM): for one small case, D_j(c) by pair enumeration with tuples,
# complexity of lambda by brute-force minimal annihilator search, F_L by direct summation; test (b) of verify.py.
import itertools, cmath
q, n, m = 3, 8, 6; k = n - m
def mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % q
    return r
def cls(f): return tuple(f[n - i] for i in range(1, m + 1))
def monics(d): return [tuple(l) + (1,) for l in itertools.product(range(q), repeat=d)]
def D_all(j):
    D = {}
    for a in monics(j):
        for b in monics(n - j):
            c = cls(mul(a, b)); D[c] = D.get(c, 0) + 1
    return D
def complexity_and_next(seq):
    """smallest L such that some monic C of degree L (C = t^L + ... ) satisfies sum_r C_r s_{i+r} = 0 for all i <= N-L-1;
    next term from any such C of minimal degree (unique when 2L <= N; else report None)."""
    N = len(seq)
    for L in range(0, N + 1):
        nxts = set()
        for low in itertools.product(range(q), repeat=L):
            C = list(low) + [1]
            if all(sum(C[r] * seq[i + r] for r in range(L + 1)) % q == 0 for i in range(N - L)):
                nxts.add((-sum(C[r] * seq[N - L + r] for r in range(L))) % q)
        if nxts: return L, (nxts.pop() if len(nxts) == 1 else None)
psi = lambda x: cmath.exp(2j * cmath.pi * (x % q) / q)
classes = {}
for lam in itertools.product(range(q), repeat=m):
    seq = [0] * k + list(lam)[::-1]  # position n-1 holds lam_{n-1} = lam[0]
    L, nx = complexity_and_next(seq)
    classes.setdefault(L, []).append((lam, nx))
print("class sizes", {L: len(v) for L, v in sorted(classes.items())}, "predicted (q-1)q^(2L-k-1) for k<L<=n/2:",
      {L: (q - 1) * q ** (2 * L - k - 1) for L in range(k + 1, n // 2 + 1)})
bad = 0; tot = 0
for j in range(k + 1, m):
    D = D_all(j)
    for c in itertools.product(range(q), repeat=m):
        val = 1
        for L in range(k + 1, min(j, n - j) + 1):
            FL = sum(psi(-sum(x * y for x, y in zip(lam, c)) - nx) for lam, nx in classes[L])
            val += FL / q ** L
        val *= q ** k; tot += 1
        if abs(val - D.get(c, 0)) > 1e-6: bad += 1
    print("j", j, "checked", q ** m, "classes; cumulative mismatches", bad)
print("TOTAL mismatches", bad, "of", tot)
