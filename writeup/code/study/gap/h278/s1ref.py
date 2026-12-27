"""O7: is section 239's S_1(Y) the Walsh transform of theta_n? Exact, own implementation."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product
from fieldref import GF, theta_vals, canon, mulz, conj

def polymod(F, Y, x):
    """Y mod x, lists low->high, x monic."""
    Y = list(Y); dx = len(x) - 1
    for i in range(len(Y) - 1, dx - 1, -1):
        c = Y[i]
        if c:
            for j in range(dx + 1):
                Y[i - dx + j] = F.sub(Y[i - dx + j], F.mul(c, x[j]))
    return Y[:dx]

def S1_spectrum(p, e, n, monicY=True):
    F = GF(p, e); q = F.q
    xs = [list(c) + [1] for c in product(range(q), repeat=n)]          # monic deg n
    Ys = [list(c) + ([1] if monicY else []) for c in
          product(range(q), repeat=(2 * n if monicY else 2 * n + 1))]
    vals = {}
    for Y in Ys:
        vec = [0] * p
        for x in xs:
            r = polymod(F, Y, x)
            vec[F.trace(r[n - 1])] += 1
        v = canon(vec, p)
        m2 = mulz(v, conj(v, p), p)
        vals.setdefault(v, 0)
        vals[v] += 1
        if m2 != tuple([q ** n] + [0] * (p - 2)):
            vals.setdefault("BAD", 0); vals["BAD"] += 1
    return F, vals

def W_spectrum(p, e, n):
    F = GF(p, e); q = F.q; th = theta_vals(F, n); bs = list(th.keys())
    vals = {}
    for y in product(range(q), repeat=n):
        vec = [0] * p
        for b in bs:
            s = th[b]
            for i in range(n): s = F.sub(s, F.mul(y[i], b[i]))
            vec[F.trace(s)] += 1
        v = canon(vec, p); vals[v] = vals.get(v, 0) + 1
    return vals

for p, e, n in [(3,1,2),(3,1,3),(5,1,2)]:
    F, sv = S1_spectrum(p, e, n)
    bad = sv.pop("BAD", 0)
    wv = W_spectrum(p, e, n)
    q = p ** e
    sv_n = {k: v for k, v in sv.items()}
    same_support = set(sv_n) == set(wv)
    # multiset equality up to the different number of summands (q^{2n} Y's vs q^n y's)
    tot_s, tot_w = sum(sv_n.values()), sum(wv.values())
    prop = all(sv_n[k] * tot_w == wv[k] * tot_s for k in sv_n) if same_support else False
    print(json.dumps({"q": q, "n": n, "S1_bent_failures": bad,
                      "num_Y": tot_s, "num_y": tot_w,
                      "distinct_S1_values": len(sv_n), "distinct_W_values": len(wv),
                      "same_value_set": same_support,
                      "proportional_multiplicities": prop,
                      "S1_values_sample": [list(k) for k in list(sv_n)[:4]],
                      "W_values_sample": [list(k) for k in list(wv)[:4]]}))
