"""Idea 38 item 3: the short-interval irreducible count as a polynomial over F_q.
I(f;h) = {g monic, deg n : deg(g-f) <= h}; pi(f;h) counted exactly by trial division.
Reduced polynomial of pi mod p in the m = n-h-1 free top coefficients; degree and density.
Prime q only (so F_q = Z/p); exact integer arithmetic."""
import numpy as np, itertools, json
from sympy import mobius

def polymulmod(a, b, p):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i+j] = (out[i+j] + x*y) % p
    return out

def divides(d, f, p):
    """does monic d divide f?  (both as coeff lists, low->high, monic)"""
    f = f[:]; dd = len(d)-1
    inv = pow(d[-1], p-2, p)
    for i in range(len(f)-1, dd-1, -1):
        c = (f[i]*inv) % p
        if c:
            for j in range(dd+1):
                f[i-dd+j] = (f[i-dd+j] - c*d[j]) % p
    return all(v == 0 for v in f)

def monics(p, deg):
    for tail in itertools.product(range(p), repeat=deg):
        yield list(tail) + [1]

def is_irred(f, p, n):
    if n == 1: return True
    for d in range(1, n//2 + 1):
        for g in monics(p, d):
            if divides(g, f, p): return False
    return True

def count_table(p, n, h):
    """pi(f;h) as an array over the m free top coefficients a_{n-1}..a_{h+1}."""
    m = n - h - 1
    tab = np.zeros((p,)*m, dtype=np.int64)
    for top in itertools.product(range(p), repeat=m):
        # f coefficients low->high: positions 0..h free inside the interval, h+1..n-1 = top
        c = 0
        for low in itertools.product(range(p), repeat=h+1):
            f = list(low) + list(reversed(top)) + [1]
            if is_irred(f, p, n): c += 1
        tab[top] = c
    return tab, m

def reduced_poly(tab, p):
    """Unique reduced polynomial over F_p of the function given by tab (mod p)."""
    q = p
    V = np.array([[pow(x, d, p) for d in range(q)] for x in range(q)], dtype=np.int64)
    Vinv = np.zeros((q, q), dtype=np.int64)
    A = np.concatenate([V % p, np.eye(q, dtype=np.int64)], axis=1)
    for i in range(q):                                   # Gauss-Jordan mod p
        piv = next(r for r in range(i, q) if A[r, i] % p)
        A[[i, piv]] = A[[piv, i]]
        A[i] = (A[i] * pow(int(A[i, i]), p-2, p)) % p
        for r in range(q):
            if r != i and A[r, i] % p:
                A[r] = (A[r] - A[r, i]*A[i]) % p
    Vinv = A[:, q:] % p
    C = (tab % p).astype(np.int64)
    for ax in range(C.ndim):
        C = np.moveaxis(np.tensordot(Vinv, np.moveaxis(C, ax, 0), axes=(1, 0)), 0, ax) % p
    return C

if __name__ == "__main__":
    out = {}
    for (p, n, h) in [(3,4,0),(3,5,0),(3,5,1),(3,6,1),(5,3,0),(5,4,1)]:
        tab, m = count_table(p, n, h)
        C = reduced_poly(tab, p)
        nz = [idx for idx in itertools.product(range(p), repeat=m) if C[idx] % p]
        deg = max((sum(i) for i in nz), default=0)
        dens = len(nz)/p**m
        tot = sum(int(mobius(d))*p**(n//d) for d in range(1, n+1) if n % d == 0)//n
        out[f"{p},{n},{h}"] = dict(m=m, degree=int(deg), max_degree=m*(p-1),
                                   density=round(dens, 4), nonzero=len(nz),
                                   count_min=int(tab.min()), count_max=int(tab.max()),
                                   total_irred_deg_n=tot, interval_size=p**(h+1))
        print(f"p={p} n={n} h={h}: m={m} vars, deg={deg}/{m*(p-1)}, density={dens:.3f} "
              f"({len(nz)}/{p**m}), counts in [{tab.min()},{tab.max()}], "
              f"interval size {p**(h+1)}, total irred {tot}", flush=True)
    json.dump(out, open('count.json','w'), indent=1)
