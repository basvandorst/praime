"""Idea 38, item 4: is theta(b) = [s^{n+1}](1/B) bent on F_q^n?
Exact arithmetic throughout: F_q by tables, character sums as integer count-vectors in Z[omega_p].
No floats anywhere."""
import numpy as np, itertools, json, sys

# ---------- F_q = F_p[z]/(f), elements encoded as base-p digit integers ----------
IRRED = {(3,2):[1,0,1], (5,2):[2,0,1], (2,2):[1,1,1]}   # f = sum coeff[i] z^i, monic

def field(q):
    """Return p, k, tables ADD, MUL, NEG, TR (trace to F_p) for F_q."""
    p, k = None, None
    for pp in (2,3,5,7,11,13):
        kk = 1
        while pp**kk <= q:
            if pp**kk == q: p, k = pp, kk
            kk += 1
    assert p is not None, q
    if k == 1:
        ADD = np.array([[(a+b) % p for b in range(q)] for a in range(q)], dtype=np.int64)
        MUL = np.array([[(a*b) % p for b in range(q)] for a in range(q)], dtype=np.int64)
        NEG = np.array([(-a) % p for a in range(q)], dtype=np.int64)
        TR  = np.arange(q, dtype=np.int64)
        return p, k, ADD, MUL, NEG, TR
    f = IRRED[(p,k)]
    def dig(a): return [(a // p**i) % p for i in range(k)]
    def und(v): return sum(v[i] * p**i for i in range(k))
    def pmul(u, v):
        w = [0]*(2*k-1)
        for i in range(k):
            for j in range(k):
                w[i+j] = (w[i+j] + u[i]*v[j]) % p
        for d in range(2*k-2, k-1, -1):          # reduce mod f (monic, deg k)
            c = w[d]
            if c:
                w[d] = 0
                for i in range(k):
                    w[d-k+i] = (w[d-k+i] - c*f[i]) % p
        return w[:k]
    ADD = np.array([[und([(dig(a)[i]+dig(b)[i]) % p for i in range(k)]) for b in range(q)]
                    for a in range(q)], dtype=np.int64)
    MUL = np.array([[und(pmul(dig(a), dig(b))) for b in range(q)] for a in range(q)], dtype=np.int64)
    NEG = np.array([und([(-dig(a)[i]) % p for i in range(k)]) for a in range(q)], dtype=np.int64)
    # trace: Tr(a) = sum_{i<k} a^{p^i}
    def powq(a, e):
        r, base = 1, a
        while e:
            if e & 1: r = MUL[r, base]
            base = MUL[base, base]; e >>= 1
        return r
    TR = np.zeros(q, dtype=np.int64)
    for a in range(q):
        s = 0
        for i in range(k):
            s = ADD[s, powq(a, p**i)]
        assert dig(s)[1:] == [0]*(k-1), (a, s)
        TR[a] = dig(s)[0]
    return p, k, ADD, MUL, NEG, TR

# ---------- theta ----------
def theta_all(q, n, tab):
    """theta(b) = c_{n+1} for every b in F_q^n, as a flat array of length q^n
    (index = sum b_j q^{j-1}, b_1 the lowest digit)."""
    p, k, ADD, MUL, NEG, TR = tab
    N = q**n
    idx = np.arange(N)
    B = [((idx // q**j) % q).astype(np.int64) for j in range(n)]   # B[j] = b_{j+1}
    c = [np.ones(N, dtype=np.int64)]                               # c_0 = 1
    for kk in range(1, n+2):
        acc = np.zeros(N, dtype=np.int64)
        for j in range(1, min(kk, n)+1):
            acc = ADD[acc, MUL[B[j-1], c[kk-j]]]
        c.append(NEG[acc])
    return c[n+1], B

# ---------- exact Walsh transform, as integer count vectors in Z[omega_p] ----------
def walsh_counts(q, n, th, tab):
    """Return array shape (q^n, p) of integer counts: entry [y, r] = #{b : Tr(theta(b)+<b,y>) = r}."""
    p, k, ADD, MUL, NEG, TR = tab
    N = q**n
    state = np.zeros((N, p), dtype=np.int64)
    state[np.arange(N), TR[th]] = 1                    # start: delta at Tr(theta(b))
    TRMUL = TR[MUL]                                    # TRMUL[a,c] = Tr(a*c)
    for j in range(n):                                 # transform axis j (variable b_{j+1})
        state = state.reshape(q**(n-1-j), q, q**j, p)
        new = np.zeros_like(state)
        for yj in range(q):
            for bj in range(q):
                sh = TRMUL[bj, yj]
                new[:, yj, :, :] += np.roll(state[:, bj, :, :], sh, axis=-1)
        state = new.reshape(N, p)
    return state

def check_bent(q, n, tab):
    """Exact test: |W(y)|^2 = q^n for every y.  |W|^2 = sum_d A_d omega^d with
    A_d = sum_r N_r N_{r+d}; equals q^n iff A_d constant in d != 0 and A_0 - A_1 = q^n."""
    p = tab[0]
    th, _ = theta_all(q, n, tab)
    C = walsh_counts(q, n, th, tab)
    A = np.stack([np.einsum('yr,yr->y', C, np.roll(C, -d, axis=1)) for d in range(p)], axis=1)
    ok_const = np.all(A[:, 1:] == A[:, 1:2]) if p > 2 else True
    ok_val = np.all(A[:, 0] - A[:, 1] == q**n)
    mods = A[:, 0] - A[:, 1]
    return bool(ok_const and ok_val), int(mods.min()), int(mods.max()), q**n

if __name__ == "__main__":
    cases = eval(sys.argv[1]) if len(sys.argv) > 1 else []
    out = {}
    for (q, n) in cases:
        tab = field(q)
        ok, lo, hi, want = check_bent(q, n, tab)
        out[f"{q},{n}"] = dict(bent=ok, min_mod2=lo, max_mod2=hi, want=want)
        print(f"q={q:3d} n={n}: bent={ok}  |W|^2 range [{lo},{hi}]  want {want}", flush=True)
    json.dump(out, open(sys.argv[2], "w") if len(sys.argv) > 2 else sys.stdout, indent=1)
