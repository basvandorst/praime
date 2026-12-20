from model import *
rows = load('tri_train.txt')
N = 300
Es = {n: E_n(n) for n in range(2, N + 1)}
Ts = {n: sum(1 for k in range(1, n) if rows[(n, k)][0] == 1) for n in range(2, N + 1)}
rng = range(20, N + 1)
viol = sum(1 for (n, k), (r, p) in rows.items() if r == 1 and EB(n, k) == 0)
print('irreducible with EB=0:', viol)
z_obs = [n for n in rng if n % 8 and Ts[n] == 0]
pz = {n: math.exp(-Es[n] / 2) for n in rng if n % 8}
print('zero degrees (n%8!=0) obs', len(z_obs), 'pred %.1f sd %.1f' % (sum(pz.values()), math.sqrt(sum(p * (1 - p) for p in pz.values()))))
num = sum((Ts[n] - Es[n]) ** 2 for n in rng); den = sum(2 * Es[n] for n in rng)
print('dispersion sum (T-E)^2 / sum 2E = %.3f' % (num / den))
hist = [0] * 10; hexp = [0.0] * 10
for (n, k), (r, p) in rows.items():
    if n < 20 or 2 * k > n: continue
    b = min(9, int(10 * k / (n / 2)))
    if r == 1: hist[b] += 1
    hexp[b] += EB(n, k)
print('k position hist obs', hist); print('k position hist exp', [round(x, 1) for x in hexp])
small = {}
for (n, k), (r, p) in rows.items():
    if n < 50 or k > 6: continue
    s = small.setdefault(k, [0, 0.0]); s[0] += (r == 1); s[1] += EB(n, k)
print('small k obs/exp', {k: (v[0], round(v[1], 1)) for k, v in sorted(small.items())})
for dn, dk in ((1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (8, 0)):
    both = 0; pe = 0.0; cnt = 0
    for (n, k), (r, p) in rows.items():
        if n < 30 or (n + dn, k + dk) not in rows or k + dk >= n + dn: continue
        e1 = EB(n, k); e2 = EB(n + dn, k + dk)
        if e1 == 0 or e2 == 0: continue
        cnt += 1
        both += (r == 1 and rows[(n + dn, k + dk)][0] == 1)
        pe += e1 * e2
    print('pair shift', (dn, dk), 'both obs', both, 'exp(indep) %.1f' % pe, 'pairs', cnt)
