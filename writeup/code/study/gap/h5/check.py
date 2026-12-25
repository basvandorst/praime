# Independent check: plain ints, trial division, no sympy. x=1e8 subsample, 120 windows; also fraction and rough count.
import random, math
def nextprime(n):
    n += 1
    while True:
        if n > 2 and n % 2 == 0: n += 1; continue
        a = 3; ok = n > 1
        while a*a <= n:
            if n % a == 0: ok = False; break
            a += 2
        if ok: return n
        n += 1
def divs_below_root(n):
    return [a for a in range(1, math.isqrt(n)+1) if n % a == 0 and a*a < n]
def spf(n):
    if n % 2 == 0: return 2
    a = 3
    while a*a <= n:
        if n % a == 0: return a
        a += 2
    return n
random.seed(11); x = 10**8; z = round(x**(5/12)); h = round(math.log(x)); K = 120
tot = small = large = rough = 0
for _ in range(K):
    p = nextprime(random.randint(x, 2*x))
    for n in range(p+1, p+h+1):
        ds = divs_below_root(n); tot += len(ds)
        s = sum(1 for a in ds if a <= z); small += s; large += len(ds) - s
        if spf(n) > z and spf(n) != n: rough += 1   # rough composite; it has exactly one split a<b with a>z
print("x=1e8 z=%d h=%d windows=%d: per window total %.2f, a<=z %.2f, a>z %.2f, rough composites %.3f, fraction a<=z %.3f" % (z, h, K, tot/K, small/K, large/K, rough/K, small/tot))
