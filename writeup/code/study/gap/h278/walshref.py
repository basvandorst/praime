"""Exact brute-force Walsh transform vs the section 319 closed form, element by element."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, sys, random
from itertools import product
from fieldref import GF, theta_vals, canon, mulz, conj

def run(p, e, n, ys=None, tag=""):
    F = GF(p, e); q = F.q; m = n // 2
    th = theta_vals(F, n)
    bs = list(th.keys())
    T = [j for j in range(1, n+1) if 2*j > n+1]
    two = F.two(); inv2 = F._inv(two) if two else None
    g_vec = [0]*p                      # Gauss sum g = sum_u psi(u^2)
    for u in range(q):
        g_vec[F.trace(F.mul(u, u))] += 1
    g = canon(g_vec, p)

    def A(j, b):
        """coefficient of b_j in theta (theta is affine in b_j for j in T)"""
        b1 = list(b); b1[j-1] = 1; b0 = list(b); b0[j-1] = 0
        return F.sub(th[tuple(b1)], th[tuple(b0)])

    def brute(y):
        v = [0]*p
        for b in bs:
            s = th[b]
            for i in range(n): s = F.sub(s, F.mul(y[i], b[i]))
            v[F.trace(s)] += 1
        return canon(v, p)

    def predicted(y):
        bstar = [0]*n
        for k in range(1, m+1):
            j = n+1-k
            Pk = A(j, tuple(bstar))                 # b_k slot still 0 -> A = P_k
            bstar[k-1] = F.mul(inv2, F.sub(y[j-1], Pk))
        lin = 0
        for i in range(1, m+1): lin = F.add(lin, F.mul(y[i-1], bstar[i-1]))
        if n % 2 == 0:
            R = th[tuple(bstar)]                    # top vars are 0 in bstar
            val = F.sub(R, lin)
            v = [0]*p; v[F.trace(val)] += q**m
            return canon(v, p), None
        # odd n: middle variable u = b_{m+1} survives
        acc = [0]*p
        lam_mu = []
        for u in range(q):
            bb = list(bstar); bb[m] = u
            s = F.sub(F.sub(th[tuple(bb)], lin), F.mul(y[m], u))
            acc[F.trace(s)] += q**m
            lam_mu.append(s)
        # check the exponent is u^2 + lam u + mu and the Gauss closed form
        mu = lam_mu[0]
        lam = F.sub(F.sub(lam_mu[1], mu), 1)        # f(1)-f(0)-1
        d = F.sub(mu, F.mul(F.mul(lam, lam), F._inv(F.scal(1, 4) if p != 2 else 1)))
        vv = [0]*p; vv[F.trace(d)] += q**m
        form = mulz(canon(vv, p), g, p)
        return canon(acc, p), form

    if ys is None:
        ys = list(product(range(q), repeat=n))
    bad_form = bad_bent = bad_gauss = 0; mods = set()
    for y in ys:
        W = brute(y); P, G = predicted(y)
        if W != P: bad_form += 1
        if G is not None and W != G: bad_gauss += 1
        mod2 = mulz(W, conj(W, p), p)
        mods.add(mod2)
        if mod2 != tuple([q**n] + [0]*(p-2)): bad_bent += 1
    res = {"tag": tag, "q": q, "p": p, "e": e, "n": n, "num_y": len(ys),
           "form_failures": bad_form, "bent_failures": bad_bent,
           "gauss_form_failures": bad_gauss,
           "distinct_|W|^2": [list(x) for x in sorted(mods)],
           "T": T, "m": m}
    print(json.dumps(res))
    return res

if __name__ == "__main__":
    cases = [(3,1,3),(3,1,4),(5,1,3),(3,2,3),(5,1,2),(3,2,2)]
    out = [run(p,e,n,tag="main") for p,e,n in cases]
    json.dump(out, open("walsh_main.json","w"), indent=1)
