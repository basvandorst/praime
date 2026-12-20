import math, collections
ex = {}
for x in [65536, 131072, 262144, 524288]:
    for l in open(f'ex{x}.txt'):
        a = l.split()
        if a[0] == 'd4_exact': ex[x] = float(a[1])
D = {65536: 2.1715974239e+11, 131072: 9.9600545461e+11, 262144: 4.5115515579e+12, 524288: 2.0340056160e+13}
g = collections.defaultdict(list)
for l in open('seeds17b.txt'):
    a = l.split()
    if len(a) < 15: continue
    x, K = int(a[0]), int(a[1]); d = dict(zip(a[3::2], map(float, a[4::2])))
    g[(x, K)].append(d)
for (x, K), L in sorted(g.items()):
    E = ex[x]; n = len(L)
    for est, se in [('d4_est', 'd4_se'), ("d4w_est", "d4w_se"), ('d4cf_est', 'd4cf_se')]:
        z = [(d[est] - E) / d[se] for d in L]
        dev = [d[est] - E for d in L]
        mz = sum(z) / n; sz = math.sqrt(sum((t - mz) ** 2 for t in z) / (n - 1))
        md = sum(dev) / n; sd = math.sqrt(sum((t - md) ** 2 for t in dev) / (n - 1))
        mse = math.sqrt(sum(d[se] ** 2 for d in L) / n)
        print(f'{x:7d} K={K:4d} n={n:2d} {est:9s} bias/D={md/D[x]:+.6f}+-{sd/math.sqrt(n)/D[x]:.6f} truesd/D={sd/D[x]:.6f} meanse/D={mse/D[x]:.6f} ratio={sd/mse:.3f} z_mean={mz:+.3f} z_sd={sz:.3f}')
