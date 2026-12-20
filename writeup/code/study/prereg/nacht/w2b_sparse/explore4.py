from tri_lib import *
import math
rows = load('tri_train.txt')
N = 300
D = 10
info = []
for g in small_irreducibles(D):
    d = g.bit_length() - 1
    if d < 2: continue
    e = order_t(g)
    info.append((d, e, [powt(i, g) for i in range(e)]))
def ordp(p):
    o, x = 1, 2 % p
    while x != 1:
        x = x * 2 % p; o += 1
    return o
def wloc(n, k, dmax):
    w = 1.0
    for d, e, pw in info:
        if d > dmax: continue
        if pw[n % e] ^ pw[k % e] ^ 1 == 0: return 0.0
        w /= 1 - 2.0 ** -d
    return w
def wgcd(n, k):
    d = math.gcd(n, k); m = n // d; w = d
    for p in prime_factors(d) if d > 1 else []:
        if m % ordp(p): return 0.0
        w *= 1 - 1 / p
    return w
viol = 0
for (n, k), (r, pat) in rows.items():
    if r == 1 and wgcd(n, k) == 0: viol += 1
print('gcd-order law violations', viol)
for dmax in (1, 4, 8, 10):
    by = {}
    for n in range(20, N + 1):
        T = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1)
        E = sum(8.0 / n * wloc(n, k, dmax) * wgcd(n, k) for k in range(1, n) if rows[(n, k)][0] > 0 and swan_odd(n, k))
        b = by.setdefault(n % 8, [0, 0.0]); b[0] += T; b[1] += E
    tot = [sum(v[0] for v in by.values()), sum(v[1] for v in by.values())]
    print(dmax, 'overall %d/%.1f = %.3f' % (tot[0], tot[1], tot[0] / tot[1]), ' '.join('%d:%d/%.1f' % (r, by[r][0], by[r][1]) for r in sorted(by)))
print('--- model B: local factors applied to F = u^m+u^(k/d)+1')
def EB(n, k, dmax, need_f_swan=True):
    if not (n % 2 == 1 or k % 2 == 1): return 0.0
    if need_f_swan and not swan_odd(n, k): return 0.0
    d = math.gcd(n, k); m = n // d; kk = k // d
    if m < 2: return 0.0
    if not swan_odd(m, kk): return 0.0
    w = 8.0 / m * wloc(m, kk, dmax)
    for p in prime_factors(d) if d > 1 else []:
        if m % ordp(p): return 0.0
        w *= 1 - 1 / p
    return w
cnt_mismatch = sum(1 for n in range(3, N + 1) for k in range(1, n) if (n % 2 or k % 2) and (EB(n, k, 1, True) > 0) != (EB(n, k, 1, False) > 0))
print('f-swan vs F-swan+cond indicator mismatches:', cnt_mismatch)
for dmax in (1, 2, 4, 6, 8, 10):
    by = {}
    for n in range(20, N + 1):
        T = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1)
        E = sum(EB(n, k, dmax) for k in range(1, n))
        b = by.setdefault(n % 8, [0, 0.0]); b[0] += T; b[1] += E
    tot = [sum(v[0] for v in by.values()), sum(v[1] for v in by.values())]
    print(dmax, 'overall %d/%.1f = %.3f' % (tot[0], tot[1], tot[0] / tot[1]), ' '.join('%d:%d/%.1f' % (r, by[r][0], by[r][1]) for r in sorted(by)))
