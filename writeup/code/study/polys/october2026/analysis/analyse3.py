import math, statistics, random
from fractions import Fraction as F
from sympy import symbols, Poly, isprime, randprime, primerange, n_order, factorint
x = symbols('x')
records = [
 ("Euler 40",   x**2 + x + 41, 0, 39),
 ("Ruby 45",    36*x**2 - 810*x + 2753, 0, 44),
 ("KT 46",      -66*x**3 + 3845*x**2 - 60897*x + 251831, 0, 45),
 ("DL49A",      F(3,4)*x**4 + F(1,2)*x**3 - F(4323,4)*x**2 + F(34415,2)*x - 62099, -16, 32),
 ("DL49B",      F(9,4)*x**4 + F(5,2)*x**3 - F(5077,4)*x**2 - F(24951,2)*x - 347, -35, 13),
 ("DL57",       (x**5 - 133*x**4 + 6729*x**3 - 158379*x**2 + 1720294*x - 6823316)/4, 0, 56),
 ("DL58",       F(1,72)*x**6 - F(5,24)*x**5 - F(1493,72)*x**4 + F(1027,8)*x**3 + F(100471,18)*x**2 - F(11971,6)*x - 57347, -42, 15),
 ("Rebert 29",  740*x**2 - 100*x + 3943, -9, 19),
 ("ours 31",    -1280*x**2 + 35520*x - 185789, 0, 30),
 ("ours 30",    5*x**4 - 330*x**3 + 9395*x**2 - 130510*x + 709337, 0, 29),
]

def uniform_prime(a, b):
    while True:
        n = random.randrange(a, b)
        if isprime(n): return n
def alternating(n):
    s = str(abs(n)); return all((int(a)+int(b)) % 2 == 1 for a, b in zip(s, s[1:]))
def stats(v):
    return {
     "dec_rev_prime": sum(1 for t in v if isprime(int(str(t)[::-1])) and int(str(t)[::-1]) != t),
     "bin_rev_prime": sum(1 for t in v if isprime(int(bin(t)[2:][::-1], 2)) and int(bin(t)[2:][::-1], 2) != t),
     "hex_rev_prime": sum(1 for t in v if isprime(int(format(t,'x')[::-1], 16)) and int(format(t,'x')[::-1], 16) != t),
     "twin(v±2)": sum(1 for t in v if isprime(t-2) or isprime(t+2)),
     "v+2 prime": sum(1 for t in v if isprime(t+2)),
     "v-2 prime": sum(1 for t in v if isprime(t-2)),
     "sophie_germain": sum(1 for t in v if isprime(2*t+1)),
     "safe": sum(1 for t in v if isprime((t-1)//2)),
     "full_reptend_10": sum(1 for t in v if t not in (2,5) and n_order(10, t) == t-1),
     "prim_root_2": sum(1 for t in v if t != 2 and n_order(2, t) == t-1),
     "digitsum_mean": statistics.mean(sum(map(int, str(t))) for t in v),
     "popcount_frac": statistics.mean(bin(t).count('1')/(t.bit_length()) for t in v),
     "nonalternating": sum(1 for t in v if not alternating(t)),
     "p-1 7-smooth": sum(1 for t in v if max(factorint(t-1)) <= 7),
    }
def size_matched_baseline(v, trials=120):
    acc = {}
    for _ in range(trials):
        sample = [uniform_prime(max(3, int(t*0.7)), int(t*1.4)+10) for t in v]
        for k, val in stats(sample).items(): acc.setdefault(k, []).append(val)
    return {k: (statistics.mean(a), statistics.pstdev(a)) for k, a in acc.items()}
def omega(P, p, r):
    per = p
    while per <= 60: per *= p
    return sum(1 for t in range(per) if int(P.eval(t)) % p == r % p) / (per/p)
for name, expr, x0, x1 in records:
    P = Poly(expr, x, domain='QQ')
    vals = [int(P.eval(t)) for t in range(x0, x1+1)]; v = [abs(t) for t in vals]
    print("="*90); print(name)
    s = stats(v); bl = size_matched_baseline(v)
    print("  size-matched baseline (observed | expected +- sd | z):")
    for k in s:
        m, sd = bl[k]; z = (s[k]-m)/sd if sd else float('nan')
        print(f"    {k:18s} {s[k]:7.2f} | {m:6.2f} +- {sd:5.2f} | {z:+5.1f}{'  <-- notable' if abs(z) >= 2.5 else ''}")
    continue
    boost_plus = boost_minus = 1.0
    detail = []
    for p in primerange(3, 60):
        wp = omega(P, p, -2); wm = omega(P, p, 2)
        boost_plus *= (1 - wp/p) / (1 - 1/p); boost_minus *= (1 - wm/p) / (1 - 1/p)
        if wp == 0 or wm == 0: detail.append(f"p={p}:{'+2 never' if wp == 0 else ''}{' ' if wp==0 and wm==0 else ''}{'-2 never' if wm == 0 else ''}")
    print(f"  Hardy-Littlewood boost for v+2 being prime vs random prime neighbour: {boost_plus:5.2f}; for v-2: {boost_minus:5.2f}")
    print("  primes p<60 for which P(x)±2 is never divisible by p:", ", ".join(detail))
