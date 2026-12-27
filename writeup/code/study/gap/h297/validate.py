"""Independent recomputation in plain Python: no numpy, no reuse of runlib.
Checks: (1) E[r(1)] = -1/4 exactly in rationals; (2) the Fourier identity; (3) the measured
lag-1 autocorrelation of psi in x; (4) the law's prediction at lags 1..5; (5) the trim effect."""
import math
from fractions import Fraction as Fr

Y = 1_112_743_072          # the Y section 339's validate.py used

# (1) exact: beta = Y/x^2 on (X,2X] lies in [1/4,1) with density (1/2) beta^{-3/2}
#     E[beta] = (1/2) int_{1/4}^{1} b^{-1/2} db = (1/2)[2 b^{1/2}] = 1/2
#     E[b^2]  = (1/2) int_{1/4}^{1} b^{1/2} db = (1/2)(2/3)(1 - 1/8) = 7/24
Eb, Eb2 = Fr(1, 2), Fr(7, 24)
assert Eb == Fr(1,2) and Eb2 == Fr(7,24)
Er1 = 6*Eb2 - 6*Eb + 1
print("(1) E[r(1)] = 6*%s - 6*%s + 1 = %s   (= %.6f)" % (Eb2, Eb, Er1, float(Er1)))
assert Er1 == Fr(-1, 4)

# (2) sum_{m>=1} cos(2 pi m u)/m^2 = pi^2 (u^2 - u + 1/6) for u in [0,1]
for u in (0.137, 0.5, 0.843):
    s = sum(math.cos(2*math.pi*m*u)/(m*m) for m in range(1, 300001))
    print("(2) u=%.3f  Fourier %.9f  pi^2 B_2(u) %.9f  diff %.2e"
          % (u, s, math.pi**2*(u*u - u + 1/6), abs(s - math.pi**2*(u*u - u + 1/6))))

# (3)+(4) rebuild psi_x from scratch
X = math.isqrt(Y)
gmin = Y / (2.0*X)**3
W = int(1.145 * gmin**(-1/3)) + 2
psi = []; betas = []; keys = []
for x in range(X+1, 2*X+1):
    x2 = x*x
    al = (Y % x)/x
    be = (Y % x2)/x2
    ga = Y/float(x)**3
    best = float('inf'); kb = 1
    for k in range(1, W+1):
        t = (k*be) % 1.0
        v = k*k*ga + min(t, 1.0 - t)
        if v < best: best, kb = v, k
    u = al - (1.0 - best)
    psi.append((u - math.floor(u)) - 0.5)
    betas.append(be)
    j = int(round(kb*be)) % kb
    n = int(round(Y/float(x2) - j/kb))
    keys.append((kb, n, j))
N = len(psi); mu = sum(psi)/N
var = sum((p-mu)**2 for p in psi)/N
def r(h):
    return sum((psi[i]-mu)*(psi[i+h]-mu) for i in range(N-h))/(N-h)/var
def law(h):
    s = 0.0
    for be in betas:
        f = (h*be) % 1.0
        s += 6*f*f - 6*f + 1
    return s/len(betas)
print("(3) n_x = %d   Var(psi) = %.6f  (1/12 = %.6f)" % (N, var, 1/12))
for h in (1, 2, 3, 4, 5):
    print("(4) h=%d  measured %+.5f   law %+.5f   diff %.5f" % (h, r(h), law(h), abs(r(h)-law(h))))

# (5) runs and the trim effect, Spearman lag-1
st = [0]
for i in range(1, N):
    if keys[i] != keys[i-1]: st.append(i)
en = [s-1 for s in st[1:]] + [N-1]
cs = [0.0]
for p in psi: cs.append(cs[-1] + p)
gam = [Y/(0.5*(st[a]+X+1 + en[a]+X+1))**3 for a in range(len(st))]
nar = [keys[st[a]][0] > 0.44*gam[a]**(-1/6) for a in range(len(st))]
def spear(v):
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    rk = [0]*n
    for pos, i in enumerate(order): rk[i] = pos
    a = [rk[i] for i in range(n-1)]; b = [rk[i] for i in range(1, n)]
    ma, mb = sum(a)/len(a), sum(b)/len(b)
    num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x-ma)**2 for x in a)*sum((y-mb)**2 for y in b))
    return num/den
for g in (0, 3):
    v = []
    for a in range(len(st)):
        if not nar[a]: continue
        lo, hi = st[a]+g, en[a]+1-g
        if hi > lo: v.append(cs[hi]-cs[lo])
    print("(5) trim g=%d: n=%d  Spearman lag-1 %+.6f" % (g, len(v), spear(v)))
print("(5) runs %d  distinct keys %d  (passages are not x-intervals)" % (len(st), len(set(keys))))
