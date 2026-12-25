"""Window parity of the prime-power count via the squarefree tower (loop 277).
PP(p, p+h] = #{prime powers in (p, p+h]} == sum_{s squarefree} [D_half((p+h)//s^2) - D_half(p//s^2)]  (mod 2),
D_half(N) = #{a < b : ab <= N} = (D(N) - isqrt(N)) / 2.  Identity: V(x) = sum_k mu(k) D_half(x//k^2) == PP(x) mod 2 (repo README identity 1),
mu(k) == |mu(k)| mod 2.  Rows s <= R = x^(1/4): individually (hull differences, only where the floors differ);
rows s > R: pair count by T-differences (hull on m = Y/s^2, cost x^(1/4)), located by bisection when nonzero."""
import sys, time
from math import isqrt
sys.path.insert(0, '/home/bas/praime/writeup/code/study/parity')
from gcount import D, T, iroot4
from hull import Stat

def D_half(N):
    if N <= 0: return 0
    return (D(N) - isqrt(N)) // 2

def sqfree_table(R):
    t = bytearray([1]) * (R + 1)
    q = 2
    while q * q <= R:
        t[q * q::q * q] = bytearray(len(range(q * q, R + 1, q * q)))
        q += 1
    return t

def is_sqfree(s):
    q = 2
    while q * q <= s:
        if s % (q * q) == 0: return False
        q += 1
    return True

def pairs_big(p, h, R):
    """#{(s, m): s > R, s^2 m in (p, p+h]} = sum_{s>R} [(p+h)//s^2 - p//s^2]."""
    x = p + h
    return T(x, R + 1, isqrt(x)) - T(p, R + 1, isqrt(p))

def locate_big(p, h, lo, hi):
    """all s in (lo, hi] with a multiple of s^2 in (p, p+h], by bisection on the pair count."""
    out = []
    def cnt(a, b):  # s in (a, b]
        if b <= a: return 0
        x = p + h
        return T(x, a + 1, min(b, isqrt(x))) - T(p, a + 1, min(b, isqrt(p)))
    def rec(a, b):
        c = cnt(a, b)
        if c == 0: return
        if b - a == 1:
            out.append((b, c)); return
        mid = (a + b) // 2
        rec(a, mid); rec(mid, b)
    rec(lo, hi)
    return out

def window_pp_parity(p, h, stats=None):
    x = p + h
    R = iroot4(x)
    sq = sqfree_table(R)
    tot = 0; nd = 0; nrows = 0
    for s in range(1, R + 1):
        if not sq[s]: continue
        N2 = x // (s * s); N1 = p // (s * s)
        if N2 == N1: continue
        nrows += 1
        tot += D_half(N2) - D_half(N1)
    C = pairs_big(p, h, R)
    nbig = 0
    if C:
        for s, c in locate_big(p, h, R, isqrt(x)):
            nbig += 1
            if not is_sqfree(s): continue
            N2 = x // (s * s); N1 = p // (s * s)
            tot += D_half(N2) - D_half(N1)
    if stats is not None:
        stats.update(rows=nrows, bigpairs=C, nbig=nbig, R=R)
    return tot & 1

def pp_direct(p, h):
    """prime powers in (p, p+h] by sympy (measurement only)."""
    import sympy
    c = 0
    for n in range(p + 1, p + h + 1):
        if sympy.isprime(n): c += 1
        else:
            pp = sympy.perfect_power(n)
            if pp and sympy.isprime(pp[0]): c += 1
    return c

if __name__ == "__main__":
    import random
    mode = sys.argv[1]
    if mode == "check":
        x0 = int(float(sys.argv[2])); n = int(sys.argv[3]); hmax = int(sys.argv[4]); seed = int(sys.argv[5])
        random.seed(seed); bad = 0; opsl = []
        for i in range(n):
            p = x0 + random.randrange(10 ** 6); h = random.randrange(1, hmax + 1)
            Stat.ops = 0; st = {}
            par = window_pp_parity(p, h, st); o = Stat.ops
            ref = pp_direct(p, h) & 1
            if par != ref: bad += 1; print("MISMATCH", p, h, par, ref)
            opsl.append(o)
        print(f"x0={x0:g} windows={n} hmax={hmax} mismatches={bad} mean_ops={sum(opsl)/n:.0f} max_ops={max(opsl)}")
    elif mode == "ops":
        x0 = int(float(sys.argv[2])); n = int(sys.argv[3]); seed = int(sys.argv[4]); hs = [int(v) for v in sys.argv[5].split(',')]
        random.seed(seed)
        for h in hs:
            opsl = []; rows = []; bigs = []
            for i in range(n):
                p = x0 + random.randrange(10 ** 6)
                Stat.ops = 0; st = {}
                window_pp_parity(p, h, st); opsl.append(Stat.ops); rows.append(st['rows']); bigs.append(st['bigpairs'])
            print(f"x0={x0:g} h={h} windows={n} mean_ops={sum(opsl)/n:.0f} ops/(x^(1/3) h^(1/6))={sum(opsl)/n/(x0**(1/3)*h**(1/6)):.2f} mean_rows={sum(rows)/n:.1f} mean_bigpairs={sum(bigs)/n:.3f}", flush=True)
    elif mode == "full":
        from parity import P_parity
        x0 = int(float(sys.argv[2]))
        Stat.ops = 0; t = time.time(); v = P_parity(x0)
        print(f"full P_parity({x0:g}) = {v} ops={Stat.ops} ops/x^(5/12)={Stat.ops/x0**(5/12):.2f} time={time.time()-t:.1f}s")
