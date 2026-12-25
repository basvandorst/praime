# F_{q^r} as r x r matrices over F_q (q prime); P_r(a) = (Tr a, ..., Tr a^m); family of Artin-Schreier L-polynomials.
import numpy as np, itertools
def irred(q, r):
    # monic irreducible of degree r<=3 over F_q (no roots suffices for r<=3); r>3: brute force by matrix order test
    for co in itertools.product(range(q), repeat=r):
        if r == 1: return co
        f = lambda x: (x**r + sum(c*x**i for i, c in enumerate(co))) % q
        if all(f(x) for x in range(q)):
            if r <= 3: return co
            C = comp(q, co); M = np.eye(r, dtype=np.int64); ok = True
            # irreducible iff x^(q^d) != x mod f for proper d | r and x^(q^r) = x  (Rabin, matrices)
            X = C.copy()
            for d in range(1, r+1):
                X = mpow(X, q, q)
                if d < r and r % d == 0 and (X == C).all(): ok = False
            if ok and (X == C).all(): return co
def comp(q, co):
    r = len(co); C = np.zeros((r, r), dtype=np.int64)
    for i in range(1, r): C[i, i-1] = 1
    for i in range(r): C[i, r-1] = (-co[i]) % q
    return C
def mpow(M, e, q):
    R = np.eye(len(M), dtype=np.int64); B = M.copy()
    while e:
        if e & 1: R = R @ B % q
        B = B @ B % q; e >>= 1
    return R
def hist(q, r, m):
    """H[c] = #{a in F_{q^r} : Tr(a^j) = c_j, j=1..m} as array of shape (q,)*m"""
    C = comp(q, irred(q, r)); pw = [np.eye(r, dtype=np.int64)]
    for i in range(1, r): pw.append(pw[-1] @ C % q)
    H = np.zeros((q,)*m, dtype=np.int64)
    for co in itertools.product(range(q), repeat=r):
        A = sum(c*p for c, p in zip(co, pw)) % q; B = np.eye(r, dtype=np.int64); t = []
        for j in range(m):
            B = B @ A % q; t.append(int(np.trace(B)) % q)
        H[tuple(t)] += 1
    return H
def family(q, m):
    """for every u in F_q^m: degree d and the d-1 Frobenius roots alpha (S_n(u) = -sum alpha^n)"""
    S = {r: np.conj(np.fft.fftn(hist(q, r, m))) for r in range(1, m)}   # S_r(u) = sum_c H_r[c] zeta^{u.c}
    fam = {}
    for u in itertools.product(range(q), repeat=m):
        d = max([j+1 for j in range(m) if u[j]] or [0])
        if d <= 1: fam[u] = (d, np.array([])); continue
        p = [-S[r][u] for r in range(1, d)]            # power sums of the roots
        e = [1.0+0j]
        for k in range(1, d):                           # Newton: k e_k = sum_{i=1..k} (-1)^(i-1) e_{k-i} p_i
            e.append(sum((-1)**(i-1)*e[k-i]*p[i-1] for i in range(1, k+1))/k)
        roots = np.roots([(-1)**k*e[k] for k in range(d)])   # prod (X - alpha_i)
        fam[u] = (d, roots)
    return fam
def Sn(fam, q, m, n):
    A = np.zeros((q,)*m, dtype=complex)
    for u, (d, roots) in fam.items():
        A[u] = q**n if d == 0 else (0 if d == 1 else -np.sum(roots**n))
    return A
def Fn(fam, q, m, n):
    """F_n(c) for all c: q^-m sum_u zeta^{-u.c} S_n(u)"""
    return np.fft.fftn(Sn(fam, q, m, n)).real / q**m
