import random, time
from f2 import *
from fq import Field, omega
K = Field(1)
rng = random.Random(99)
bad = 0
for _ in range(400):
    n = rng.randint(1, 120)
    f = rng.getrandbits(n) | (1 << n)
    if rng.random() < 0.3:
        g = rng.getrandbits(5) | 32
        f = clmul(clmul(f, g), g)
    fl = [(f >> i) & 1 for i in range(f.bit_length())]
    if omega2(f) != omega(K, fl): bad += 1
print('omega2 vs list omega mismatches', bad)
for n in range(1, 15):
    s = sum(lam2(f | (1 << n)) for f in range(1 << n))
    exp = 2 ** (n // 2) if n % 2 == 0 else -2 ** ((n + 1) // 2)
    assert s == exp, (n, s)
print('liouville sums ok to 14')
t = time.time()
for _ in range(200):
    f = rng.getrandbits(180) | (1 << 180)
    omega2(f)
print('deg180 omega2 ms', (time.time() - t) / 200 * 1000)
