from model import *
rows = load('tri_train.txt')
N = 300
pr = set(primes_upto(1000))
data = []
for n in range(40, N + 1):
    if n % 8 == 0: continue
    T1 = 0; E1 = 0.0; V1 = 0.0
    for k in range(1, n):
        if math.gcd(n, k) != 1: continue
        p = EC(n, k, None)
        T1 += rows[(n, k)][0] == 1; E1 += p; V1 += 2 * p
    if E1 == 0: continue
    data.append((n, T1, E1, V1))
def report(name, f):
    groups = {}
    for n, T1, E1, V1 in data:
        g = groups.setdefault(f(n), [0, 0.0, 0.0]); g[0] += T1; g[1] += E1; g[2] += V1
    print(name, ' '.join('%s:%d/%.1f(z%.1f)' % (key, v[0], v[1], (v[0] - v[1]) / v[2] ** .5) for key, v in sorted(groups.items())))
report('prime', lambda n: n in pr)
report('omega', lambda n: len(prime_factors(n)))
report('n%3', lambda n: n % 3)
report('n%5', lambda n: n % 5)
report('n%7', lambda n: n % 7)
report('n%8', lambda n: n % 8)
report('n%16', lambda n: n % 16)
report('n%12', lambda n: n % 12)
report('ndiv', lambda n: min(8, sum(1 for d in range(1, n + 1) if n % d == 0)))
report('2-adic', lambda n: (n & -n))
