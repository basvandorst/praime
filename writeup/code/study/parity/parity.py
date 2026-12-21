"""Parity pipelines built on the mu-free towers.

  pi(x) mod 2 :  P(x) := sum_j pi(x^(1/j)) == sum_{t2^4 t3^8 ... <= x} G(x // (t2^4 t3^8 ...))  (mod 2)
                 pi(x) == P(x) - sum_{j>=2} pi(x^(1/j))                                      (mod 2)
  Q(y) mod 2  :  Q(y) == sum_{e2^4 e3^8 ... <= y} S_sq(y // (e2^4 e3^8 ...))                 (mod 2),  S_sq(Z) = sum_{t<=sqrt Z} floor(Z/t^2)
                 and Q(y) == M(y) (mod 2).
"""
import sys, time
from math import isqrt
from gcount import G, G_direct, T, iroot4
from hull import Stat

SMALL_G = 20000      # below this, G by the direct sum
SMALL_S = 2000       # below this, S_sq by the direct sum

def iroot(n, k):
    r = int(round(n ** (1.0 / k)))
    while r ** k > n: r -= 1
    while (r + 1) ** k <= n: r += 1
    return r

def tower_parity(x, leaf):
    """sum over tuples (t2, t3, ...) with t2^4 t3^8 ... <= x of leaf(x // (t2^4 t3^8 ...)), mod 2."""
    total = 0
    def rec(Z, e):
        nonlocal total
        if 2 ** e > Z:
            total ^= leaf(Z)
            return
        t = 1
        while t ** e <= Z:
            rec(Z // (t ** e), 2 * e)
            t += 1
    rec(x, 4)
    return total & 1

def G_parity(Z):
    if Z < SMALL_G:
        return G_direct(Z) & 1
    return G(Z)[0] & 1

def S_sq(Z):
    if Z < SMALL_S:
        return sum(Z // (t * t) for t in range(1, isqrt(Z) + 1))
    return T(Z, 1, isqrt(Z))

# small-prime table for the recursion's leaves
_LIM = 1 << 20
_sieve = bytearray([1]) * (_LIM + 1); _sieve[0] = _sieve[1] = 0
for i in range(2, isqrt(_LIM) + 1):
    if _sieve[i]:
        _sieve[i * i::i] = bytearray(len(range(i * i, _LIM + 1, i)))
_pi = [0] * (_LIM + 1)
for i in range(1, _LIM + 1):
    _pi[i] = _pi[i - 1] + _sieve[i]

def P_parity(x):
    return tower_parity(x, G_parity)

def pi_parity(x):
    if x <= _LIM:
        return _pi[x] & 1
    p = P_parity(x)
    j = 2
    while 2 ** j <= x:
        p ^= pi_parity(iroot(x, j))
        j += 1
    return p

def Q_parity(y):
    return tower_parity(y, S_sq)

PI10 = [0,4,25,168,1229,9592,78498,664579,5761455,50847534,455052511,4118054813,37607912018,346065536839,
        3204941750802,29844570422669,279238341033925,2623557157654233,24739954287740860,234057667276344607,
        2220819602560918840,21127269486018731928,201467286689315906290]   # OEIS A006880

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "pi":
        kmax = int(sys.argv[2])
        for k in range(1, kmax + 1):
            t = time.time(); Stat.ops = 0
            p = pi_parity(10 ** k)
            ok = (p == PI10[k] & 1) if k < len(PI10) else None
            print(f"pi(10^{k}) mod 2 = {p}   known parity {PI10[k] & 1 if k < len(PI10) else '?'}   agree={ok}   ops={Stat.ops}  ops/sqrt={Stat.ops/10**(k/2):.3f}  {time.time()-t:.1f}s", flush=True)
    elif mode == "q":
        kmax = int(sys.argv[2])
        bfile = {}
        for line in open(sys.argv[3]):
            n, v = line.split(); bfile[int(n)] = int(v)
        for k in range(1, kmax + 1):
            t = time.time(); Stat.ops = 0
            p = Q_parity(10 ** k)
            ok = (p == bfile[k] & 1) if k in bfile else None
            print(f"Q(10^{k}) mod 2 = {p}   A071172 parity {bfile[k] & 1 if k in bfile else '?'}   agree={ok}   ops={Stat.ops}  ops/y^(1/4)={Stat.ops/10**(k/4):.2f}  {time.time()-t:.1f}s", flush=True)
    elif mode == "pix":
        x = int(sys.argv[2]); t = time.time(); Stat.ops = 0
        print(f"pi({x}) mod 2 = {pi_parity(x)}  ops={Stat.ops} {time.time()-t:.1f}s")
