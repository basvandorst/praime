import sys, random
sys.dont_write_bytecode = True
from f2 import *
random.seed(11)

def berl_trace(f):
    f1, f2_, f3, f4 = (hasse(f, k) for k in (1, 2, 3, 4))
    num = mul(8, mul(mul(f2_, f2_), f2_) ^ mul(mul(f1, f2_), f3) ^ mul(mul(f1, f1), f4))
    den = mul(mul(f1, f1), f1)
    z = mulmod(num, inv(den, f), f)
    N = deg(f)
    return (N + N * (N - 1) // 2 + trace(z, f)) % 2

tested = bad = 0
for N in range(1, 15):
    for f in range(1 << N, 2 << N):
        if gcd(f, deriv(f)) != 1:
            continue
        tested += 1
        if (mu(f) == -1) != (berl_trace(f) == 1):
            bad += 1
for _ in range(3000):
    N = random.randint(15, 60)
    f = (1 << N) | random.getrandbits(N)
    if gcd(f, deriv(f)) != 1:
        continue
    tested += 1
    if (mu(f) == -1) != (berl_trace(f) == 1):
        bad += 1
print('squarefree f tested', tested, 'mismatches', bad)
