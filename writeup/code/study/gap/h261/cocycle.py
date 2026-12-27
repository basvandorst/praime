"""Idea 38 item 4: the functional equation for theta, derived from the section's cocycle.
G_n = U/U_{n+1}, U = 1 + sF_q[[s]]; sigma = the degree-<=n polynomial section.
sigma(a)sigma(b) = sigma(ab)(1 + omega(a,b)s^{n+1} + ...),  omega(a,b) = sum_{i+j=n+1} a_i b_j
sigma(b)^{-1}      = sigma(b^{-1})(1 + theta(b)s^{n+1} + ...)
  =>  theta(ab) = theta(a) + theta(b) + omega(a,b) + omega(iota a, iota b),  iota = inversion.
Verified here exactly over F_q by brute force."""
import numpy as np, json, itertools
from bent import field

def inv_coeffs(b, q, tab, upto):
    """coefficients c_1..c_upto of 1/B, B = 1 + sum b_j s^j (b 1-indexed list)."""
    p, k, ADD, MUL, NEG, TR = tab
    n = len(b)
    c = [1]
    for kk in range(1, upto+1):
        acc = 0
        for j in range(1, min(kk, n)+1):
            acc = ADD[acc, MUL[b[j-1], c[kk-j]]]
        c.append(NEG[acc])
    return c

def mul_trunc(a, b, q, tab, n):
    """group product in G_n: coefficients of (A*B) truncated to degree n."""
    p, k, ADD, MUL, NEG, TR = tab
    A = [1] + list(a); B = [1] + list(b)
    out = [0]*(n+1); out[0] = 1
    for i in range(n+1):
        for j in range(n+1-i):
            if i+j >= 1:
                out[i+j] = ADD[out[i+j], MUL[A[i], B[j]]]
    return out[1:]

def check(q, n):
    tab = field(q); p, k, ADD, MUL, NEG, TR = tab
    th = lambda v: inv_coeffs(list(v), q, tab, n+1)[n+1]
    iota = lambda v: inv_coeffs(list(v), q, tab, n)[1:]
    def omega(u, v):
        s = 0
        for i in range(1, n+1):
            j = n+1-i
            if 1 <= j <= n: s = ADD[s, MUL[u[i-1], v[j-1]]]
        return s
    bad = 0; tot = 0
    for a in itertools.product(range(q), repeat=n):
        for b in itertools.product(range(q), repeat=n):
            tot += 1
            lhs = th(mul_trunc(a, b, q, tab, n))
            rhs = ADD[ADD[th(a), th(b)], ADD[omega(list(a), list(b)), omega(iota(a), iota(b))]]
            if lhs != rhs: bad += 1
    return bad, tot

if __name__ == "__main__":
    out = {}
    for (q, n) in [(3,2),(3,3),(3,4),(5,2),(5,3),(7,2),(9,2)]:
        bad, tot = check(q, n)
        out[f"{q},{n}"] = dict(failures=bad, pairs=tot)
        print(f"q={q} n={n}: functional-equation failures {bad} of {tot} pairs", flush=True)
    json.dump(out, open('cocycle.json','w'), indent=1)
