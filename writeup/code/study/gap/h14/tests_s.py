# Structure tests on S(x) mod 2 (equivalently D(x) mod 4) for x <= X.
import numpy as np, math
X = 10**6
d = np.zeros(X+1, np.int64)
for a in range(1, X+1): d[a::a] += 1
Dc = np.cumsum(d)                      # D(x)
x = np.arange(X+1); N = np.floor(np.sqrt(x)).astype(np.int64)
assert np.all((Dc - N) % 2 == 0)       # classical parity
S = (Dc + N*N)//2                      # S(x) = sum_{a<=N} floor(x/a)
s = (S & 1)[1:]; xs = x[1:]
print("mean of S mod 2:", s.mean())
def corr(u, v): return np.corrcoef(u.astype(float), v.astype(float))[0,1]
cands = {"N mod 2": N[1:] & 1, "x mod 2": xs & 1, "floor(x/2) mod 2": (xs//2)&1, "x mod 4 >=2": (xs//2)&1,
         "bit2 of x": (xs//4)&1, "d(x) mod 2 (square)": d[1:]&1, "d(x) mod 4 in {0}": (d[1:]%4==0).astype(int),
         "D(x) mod 2 (=N)": Dc[1:]&1, "floor(sqrt(x/2)) mod 2": np.floor(np.sqrt(xs/2)).astype(int)&1,
         "N(N+1)/2 mod 2": ((N[1:]*(N[1:]+1))//2)&1, "number of odd divisors mod 2 ... (odd part square)": None}
# odd divisors count parity = odd part of x is a square
op = xs.copy()
while True:
    m = (op % 2 == 0)
    if not m.any(): break
    op[m] //= 2
r = np.floor(np.sqrt(op)).astype(np.int64); cands["odd part of x is a square"] = (r*r == op).astype(int)
for k, v in cands.items():
    if v is None: continue
    print("%-45s corr %+.4f" % (k, corr(s, v)))
# autocorrelation
e = 1 - 2*s.astype(float)
for lag in (1,2,3,4,8,16,100,1000):
    print("autocorr lag %5d: %+.4f" % (lag, np.mean(e[:-lag]*e[lag:])))
# random walk growth
for Xk in (10**3, 10**4, 10**5, 10**6):
    W = e[:Xk].sum(); print("walk sum (-1)^S up to %7d: %+8d  / sqrt = %+.2f" % (Xk, W, W/math.sqrt(Xk)))
# S mod 2 vs x mod 8 table
for rcl in range(8):
    m = xs % 8 == rcl; print("x mod 8 = %d: mean S mod 2 = %.4f" % (rcl, s[m].mean()))
# D mod 4 distribution
D4 = Dc[1:] % 4
print("D mod 4 freq:", [float((D4==j).mean()) for j in range(4)])
# runs: length distribution of constant S mod 2
ch = np.nonzero(np.diff(s))[0]; L = np.diff(ch); print("mean run length %.3f (random: 2), max %d" % (L.mean(), L.max()))
