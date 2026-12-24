# Delta = E[S^prime] - delta_z E[S^(z)] versus the squares s^2 in the sieved window (column (s^2/k) = 1 for gcd(k,s)=1).
import numpy as np, sys
from sympy import primerange
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor
tag = sys.argv[1]
d = np.load(f"permean_{tag}.npz"); js, c, csq, isp, smallest, ks = d["js"], d["c"], d["csq"], d["isp"], d["smallest"], d["ks"]
K = int(d["K"]); P = int(isp.sum()); rest = c - csq
s = np.sqrt(js).round().astype(np.int64); issq = s * s == js
print(f"[{tag}] P={P} K={K} squares in window: {issq.sum()} (s from {s[issq].min()} to {s[issq].max()}), mean c(s^2)={c[issq].mean():.4f}")
Ep = c[isp].sum()
print(f"E[S^prime] = {Ep:.2f}")
print(" z     J   delta  delta*E[S^(z)]  squares: n  delta*sum c(s^2)   thinned mean without squares   Delta_total   Delta+sq  (= residual)")
for z in (7, 13, 29, 71, 199, 499, 1000):
    m = smallest > z
    if z == 1000: m = isp.copy()
    J = m.sum(); delta = P / J
    sq = m & issq
    tot = delta * c[m].sum(); sqc = delta * c[sq].sum()
    print(f"{z:4d} {J:6d} {delta:.4f}  {tot:8.2f}        {sq.sum():3d}   {sqc:6.2f}            {tot - sqc:7.2f}              {Ep - tot:6.2f}     {Ep - tot + sqc:6.2f}")
# derived c(s^2) = prod_{l | s} l/(l+1) (k odd squarefree: density of l | k among them is 1/(l+1)) vs exact
spf = spf_sieve(int(s[issq].max()) + 1)
for sv, cv in zip(s[issq], c[issq]):
    pred = 1.0
    for l in factor(int(sv), spf): pred *= l / (l + 1)
    print(f"  s={sv} factors={factor(int(sv), spf)} c exact={cv:.4f} derived={pred:.4f}")
# smooth/rough split of the squares' contribution (z=7 reference): core of |s^2 - k| 7-smooth or not
core_max = int(max(js.max(), ks.max()) + 1)
core = np.arange(core_max, dtype=np.int64)
for q in range(2, int(core_max ** 0.5) + 1):
    q2 = q * q
    while True:
        mm = core % q2 == 0; mm[0] = False
        if not mm.any(): break
        core[mm] //= q2
def smooth7(n):
    for q in (2, 3, 5, 7):
        while n % q == 0: n //= q
    return n == 1
sm_flags = np.array([smooth7(int(x)) for x in range(1, 2 * 3 * 5 * 7 * 11 * 13 + 1)])  # not used directly
m7 = smallest > 7; delta7 = P / m7.sum()
tot_sm = tot_ro = 0.0
for sv in s[issq & m7]:
    n = np.abs(ks - sv * sv); cr = core[n]
    # 7-smooth core test vectorised: strip 2,3,5,7
    t = cr.copy()
    for q in (2, 3, 5, 7):
        while True:
            z_ = t % q == 0
            if not z_.any(): break
            t[z_] //= q
    sm = (t == 1) & (n > 0)
    sym = np.array([1 if np.gcd(int(k), int(sv)) == 1 else 0 for k in ks])
    tot_sm += delta7 * (sym * sm).sum() / K; tot_ro += delta7 * (sym * (~sm)).sum() / K
print(f"squares' thinned contribution at z=7 split: smooth {tot_sm:.2f}, rough {tot_ro:.2f}  (10f measured shifts: smooth +0.57, rough -6.36 on A)")
