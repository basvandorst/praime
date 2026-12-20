from model import *
rows = load('tri_train.txt')
N = 300
Es = {n: E_n(n) for n in range(2, N + 1)}
Ts = {n: sum(1 for k in range(1, n) if rows[(n, k)][0] == 1) for n in range(2, N + 1)}
for lo in (20, 100, 200):
    rng = range(lo, N + 1)
    by = {}
    for n in rng:
        b = by.setdefault(n % 8, [0, 0.0, 0, 0.0]); b[0] += Ts[n]; b[1] += Es[n]
        if n % 8:
            b[2] += Ts[n] == 0; b[3] += math.exp(-Es[n] / 2)
    t = sum(v[0] for v in by.values()); e = sum(v[1] for v in by.values())
    print(lo, 'T %d E %.1f ratio %.3f' % (t, e, t / e), ' | '.join('%d: %d/%.1f z%d/%.1f' % (r, v[0], v[1], v[2], v[3]) for r, v in sorted(by.items())))
print([(n, Ts[n], round(Es[n], 2)) for n in range(100, N + 1) if n % 8 in (3, 5)])
