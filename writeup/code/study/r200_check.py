"""Round 200, independent check.  (1) Pair counts: sympy.primerange to 1e8, the registered grid points <= 1e8,
compared with r200_counts.json to the last digit.  (2) S_0^c(q, v) by direct summation of (S_q({0,h}) - 1) e^{-h/H}
(S_q by trial factorisation, no L-functions, no characters) at H = 2000 and 4000, against the closed forms
S0c_los / S0c_ours of r200_lib (expected agreement ~1e-3, remainder O(H^{-1/2})-type), and c_2 through (2.20)
from the direct S_0^c against the (2.23) values in r200_pred.json; q = 8 against LOS's quoted closed values.
usage: python3 r200_check.py  -> r200_check.json"""
import json, math
import numpy as np
from sympy import primerange, factorint, totient
from r200_lib import S0c_los, S0c_ours, c2_from_S0c, units, Bq, eps_q
import mpmath as mp

QS = (3, 4, 5, 8, 10)
X0 = 1_000_000; XC = 100_000_000
out = {}

# ---- (1) counts
cnt = json.load(open('r200_counts.json'))
grid = [c for c in cnt["GRID"] if X0 < c <= XC * 1.0000001]
def gkey(c):
    for k in cnt["counts"]["3"]:
        if abs(float(k) - c) < 1e-6 * c: return k
    raise KeyError(c)
pr = np.array(list(primerange(X0 - 1000, XC + 2000)), dtype=np.int64)
worst = 0
for q in QS:
    pn, pn1 = pr[:-1], pr[1:]
    key = (pn % q) * q + (pn1 % q)
    for c in grid:
        sel = (pn > X0) & (pn <= c)
        mine = np.bincount(key[sel], minlength=q * q)
        theirs = np.array(cnt['counts'][str(q)][gkey(c)])
        worst = max(worst, int(np.abs(mine - theirs).max()))
out['counts_max_abs_diff_to_1e8'] = worst
print("pair counts, sympy vs sieve, max |diff| over q and grid points <= 1e8:", worst)

# ---- (2) S_0^c by direct summation
def Sq_of(q, h):
    f = factorint(h); val = 1.0
    for p in primerange(2, 2000):             # product over p not | q up to 2000, exact factors; tail product below
        if q % p == 0: continue
        nu = 1 if h % p == 0 else 2
        val *= (1 - nu / p) / (1 - 1 / p) ** 2
    # tail p > 2000: prod (1 - 1/(p-1)^2) for p not | h (all large p here since h < 2000*... assume h < 2000^2)
    return val
C2tail = float(mp.fprod([1 - 1 / (mp.mpf(p) - 1) ** 2 for p in primerange(2000, 200000)])) * 0.9999999  # placeholder replaced below
# exact tail: prod_{p > 2000} (1 - 1/(p-1)^2) = C2 / prod_{p <= 2000, p>2}(1 - 1/(p-1)^2)
C2 = 0.6601618158468695739
tail = C2 / float(mp.fprod([1 - 1 / (mp.mpf(p) - 1) ** 2 for p in primerange(3, 2000)]))
res = {}
for q in QS:
    HMAX = 240000
    S = np.zeros(HMAX + 1)
    # vectorised S_q: start with base, multiply (p-1)/(p-2) for p | h, p not | q, p > 2; p = 2 handled by parity if q odd
    base = tail * float(mp.fprod([1 - 1 / (mp.mpf(p) - 1) ** 2 for p in primerange(3, 2000) if q % p != 0]))
    S[:] = base; S[0] = 0
    if q % 2: S[1::2] = 0; S[2::2] *= 2
    for p in primerange(3, HMAX + 1):
        if q % p == 0: continue
        S[p::p] *= (p - 1) / (p - 2)
    h = np.arange(HMAX + 1)
    for v in range(q):
        if (q % 2 == 0) and (v % 2): continue
        sel = (h % q == v) & (h > 0)
        row = {}
        for H in (2000.0, 4000.0):
            direct = float(np.sum((S[sel] - 1) * np.exp(-h[sel] / H)))
            if v == 0: direct += int(totient(q)) / (2 * q) * math.log(H)
            row[H] = direct
        row['los'] = float(S0c_los(q, v)); row['ours'] = float(S0c_ours(q, v))
        res[f"{q},{v}"] = row
        print("q=%2d v=%2d direct(H=2000) %+.5f direct(H=4000) %+.5f  LOS %+.5f  ours %+.5f" % (q, v, row[2000.0], row[4000.0], row['los'], row['ours']))
out['S0c'] = res
# c_2 through (2.20) from the direct (H = 4000) values vs (2.23) in r200_pred.json
pred = json.load(open('r200_pred.json'))
worstc = 0
for q in QS:
    S0c_dir = lambda qq, v: mp.mpf(res[f"{qq},{v % qq}"][4000.0])
    for a in units(q):
        for b in units(q):
            c = float(c2_from_S0c(q, a, b, S0c_dir)); ref = pred['c2'][str(q)][f"{a},{b}"]
            worstc = max(worstc, abs(c - ref))
out['c2_direct_vs_closed_max_diff'] = worstc
print("c_2 via (2.20) from direct sums (H = 4000) vs closed (2.23): max |diff| =", worstc)
q8 = {k: pred['c2']['8'][k] for k in ('1,1', '1,3', '1,5', '1,7')}
quoted = {'1,1': (5 * math.log(2) - 3 * math.log(math.pi)) / 2, '1,3': (math.log(math.pi) - math.log(2)) / 2,
          '1,5': (math.log(math.pi) - 3 * math.log(2)) / 2, '1,7': (math.log(math.pi) - math.log(2)) / 2}
out['q8_quoted_max_diff'] = max(abs(q8[k] - quoted[k]) for k in q8)
print("q = 8 against LOS's quoted values: max |diff| =", out['q8_quoted_max_diff'])
json.dump(out, open('r200_check.json', 'w'), indent=1)
