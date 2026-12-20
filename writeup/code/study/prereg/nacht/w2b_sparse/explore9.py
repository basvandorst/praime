from model import *
rows = load('tri_train.txt')
irr = lambda m, kk: (m == 1) or ((m, kk) in rows and rows[(m, kk)][0] == 1)
N = 300
def pairs(n):
    out = []
    for k in range(1, n // 2 + 1):
        p = EC(n, k, irr)
        if p == 0: continue
        out.append((k, p, 2 * k != n))
    return out
for lo in (20, 100, 200):
    z = 0; pz = 0.0; vz = 0.0; num = 0.0; den = 0.0; num1 = 0.0; den1 = 0.0
    for n in range(lo, N + 1):
        if n % 8 == 0: continue
        ps = pairs(n)
        q = 1.0
        for k, p, dbl in ps: q *= max(0.0, 1 - min(p, 1.0))
        T = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1)
        z += T == 0; pz += q; vz += q * (1 - q)
        E = sum((2 if dbl else 1) * p for k, p, dbl in ps)
        V = sum((4 if dbl else 1) * p * (1 - min(p, 1)) for k, p, dbl in ps)
        num += (T - E) ** 2; den += V
        T1 = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1 and math.gcd(n, k) == 1)
        E1 = sum(2 * p for k, p, dbl in ps if math.gcd(n, k) == 1)
        V1 = sum(4 * p * (1 - p) for k, p, dbl in ps if math.gcd(n, k) == 1)
        num1 += (T1 - E1) ** 2; den1 += V1
    print(lo, 'zeros obs', z, 'pred %.1f sd %.1f' % (pz, vz ** .5), 'dispersion total %.3f coprime %.3f' % (num / den, num1 / den1))
