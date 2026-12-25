# Fork gapH6 (loops 250-253). Depth-d core pair counts D_j(c) in F_q[t]: brute force, Fourier/annihilator formula,
# linear-complexity grouping, and the test "is D_j(c) a function of the complexity profile of c".
# Conventions as gap/h3: class of monic f of degree n = (f_{n-1}, ..., f_{n-m}) (top m coefficients).
import numpy as np, itertools, sys, json, time

def all_monic_coeffs(q, d):
    """array (q^d, d+1) of coefficient vectors low->high, monic."""
    if d == 0: return np.ones((1, 1), dtype=np.int64)
    grids = np.indices([q] * d).reshape(d, -1).T  # (q^d, d) low coefficients
    return np.concatenate([grids, np.ones((grids.shape[0], 1), dtype=np.int64)], axis=1)

def pair_counts(q, n, m, j):
    """D_j(c) for all classes c (as array indexed by class code in base q, c_1 most significant), via all pairs."""
    A = all_monic_coeffs(q, j); B = all_monic_coeffs(q, n - j)
    k = n - m
    D = np.zeros(q ** m, dtype=np.int64)
    w = q ** np.arange(m - 1, -1, -1)  # c_1 = f_{n-1} most significant
    for a in A:
        # product coefficients: conv of a (len j+1) with each b (len n-j+1) -> len n+1
        P = np.zeros((B.shape[0], n + 1), dtype=np.int64)
        for i, x in enumerate(a):
            if x: P[:, i:i + B.shape[1]] += x * B
        P %= q
        top = P[:, n - 1:n - m - 1:-1] if m > 0 else P[:, :0]  # f_{n-1} .. f_{n-m}
        codes = top @ w
        np.add.at(D, codes, 1)
    return D

def code_to_class(code, q, m):
    c = []
    for _ in range(m):
        c.append(code % q); code //= q
    return tuple(c[::-1])  # (c_1 .. c_m)

def annihilator_charsum(q, n, m, j, lam):
    """S_j(lambda)/q^{n-j} = sum over monic a of degree j annihilating lambda (sum_r lam_{r+s} a_r = 0, s < n-j)
    of psi(sum_{r<j} lam_{n-j+r} a_r), psi(x) = exp(2 pi i x/q); lam = (lam_{n-1}, ..., lam_{n-m})."""
    lam_full = np.zeros(n, dtype=np.int64)
    for idx, i in enumerate(range(n - 1, n - m - 1, -1)): lam_full[i] = lam[idx]
    A = all_monic_coeffs(q, j)
    # conditions: for s in 0..n-j-1: sum_{r=0}^{j} lam_full[r+s] a_r == 0
    ok = np.ones(A.shape[0], dtype=bool)
    for s in range(n - j):
        ok &= ((A @ lam_full[s:s + j + 1]) % q) == 0
    ell = (A[:, :j] @ lam_full[n - j:n]) % q
    w = np.exp(2j * np.pi / q)
    return np.sum(w ** ell[ok]), int(ok.sum())

def annihilator_count(q, n, m, j, lam):
    """N_j(lambda) = #{a monic deg j : sum_r lam_{r+s} a_r = 0 for s = 0..n-j-1}, lam_i for i in [n-m, n-1], else 0.
    lam given as tuple (lam_{n-1}, ..., lam_{n-m}) matching the class ordering."""
    lam_full = np.zeros(n, dtype=np.int64)
    for idx, i in enumerate(range(n - 1, n - m - 1, -1)): lam_full[i] = lam[idx]
    # linear system in a_0..a_{j-1} (a_j = 1): for s in 0..n-j-1: sum_{r=0}^{j} lam_full[r+s] a_r = 0
    rows = []; rhs = []
    for s in range(n - j):
        row = [lam_full[r + s] for r in range(j)]
        rows.append(row); rhs.append((-lam_full[j + s]) % q)
    M = np.array(rows, dtype=np.int64) % q; b = np.array(rhs, dtype=np.int64) % q
    return count_affine_solutions(M, b, q)

def rank_mod_p(M, q):
    M = M.copy() % q; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % q: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * inv) % q
        for i in range(rows):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % q
        r += 1
        if r == rows: break
    return r

def count_affine_solutions(M, b, q):
    if M.shape[1] == 0:
        return 1 if not np.any(b % q) else 0
    r1 = rank_mod_p(M, q); r2 = rank_mod_p(np.concatenate([M, b[:, None]], axis=1), q)
    return 0 if r2 > r1 else q ** (M.shape[1] - r1)

def linear_complexity_profile(seq, q):
    """Berlekamp-Massey over F_q: returns list of complexities L_1..L_N of the prefixes."""
    N = len(seq); C = [1]; Bp = [1]; L = 0; mm = 1; bb = 1; prof = []
    for i in range(N):
        d = seq[i]
        for t in range(1, L + 1):
            if t < len(C): d = (d + C[t] * seq[i - t]) % q
        d %= q
        if d == 0:
            mm += 1
        elif 2 * L <= i:
            T = C[:]
            coef = (d * pow(bb, q - 2, q)) % q
            C = C + [0] * (len(Bp) + mm - len(C))
            for t in range(len(Bp)): C[t + mm] = (C[t + mm] - coef * Bp[t]) % q
            L = i + 1 - L; Bp = T; bb = d; mm = 1
        else:
            coef = (d * pow(bb, q - 2, q)) % q
            C = C + [0] * max(0, len(Bp) + mm - len(C))
            for t in range(len(Bp)): C[t + mm] = (C[t + mm] - coef * Bp[t]) % q
            mm += 1
        prof.append(L)
    return prof

if __name__ == "__main__":
    q, n, m, j = map(int, sys.argv[1:5])
    t0 = time.time()
    D = pair_counts(q, n, m, j)
    print("q n m j", q, n, m, j, "k", n - m, "depth", min(j - (n - m), m - j), "h", q ** (n - m),
          "mean", D.mean(), "var", D.var(), "distinct", len(set(D.tolist())), "time %.1f" % (time.time() - t0))
