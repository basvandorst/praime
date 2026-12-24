# Checks for PROOF.md: (a) Weyl denominator identity prod_{i<j}(cos t_i - cos t_j) prod_i sin t_i = c_G det[sin(k t_i)]; (b) E_USp(2G)[(tr U^n)^2] = 2G for n >= 2G, and the values for n < 2G.
import numpy as np, math, itertools
rng = np.random.default_rng(1)
for G in range(1, 6):
    t = rng.uniform(0, math.pi, size=(5, G)); ratios = []
    for th in t:
        lhs = np.prod([math.cos(th[i]) - math.cos(th[j]) for i in range(G) for j in range(i + 1, G)]) * np.prod(np.sin(th))
        rhs = np.linalg.det(np.array([[math.sin(k * th[i]) for k in range(1, G + 1)] for i in range(G)]))
        ratios.append(lhs / rhs)
    print('G=%d: lhs/det constant? %s (c_G = %.6f, expected 2^{-G(G-1)} = %.6f)' % (G, np.allclose(ratios, ratios[0]), ratios[0], 2.0 ** (-G * (G - 1))))
def usp(G, ns, NG):
    th = (np.arange(NG) + 0.5) * math.pi / NG; gr = np.meshgrid(*([th] * G), indexing='ij'); dens = np.ones_like(gr[0])
    for i in range(G):
        dens = dens * np.sin(gr[i]) ** 2
        for j in range(i + 1, G): dens = dens * (np.cos(gr[i]) - np.cos(gr[j])) ** 2
    dens /= dens.sum()
    return {n: float(((sum(2 * np.cos(n * g) for g in gr)) ** 2 * dens).sum()) for n in ns}
for G, NG in ((1, 4000), (2, 700), (3, 140), (4, 50)):
    m = usp(G, range(1, 2 * G + 6), NG)
    ok = all(abs(m[n] - 2 * G) < 1e-6 for n in range(2 * G, 2 * G + 6))
    print('USp(%d): n -> E[(tr U^n)^2]: %s | identity 2G for n >= 2G: %s' % (2 * G, ', '.join('%d:%.4f' % (n, v) for n, v in m.items()), 'PASS' if ok else 'FAIL'))
# predicted values for G < n < 2G from the proof: 2G + cross terms; compare with the formula derived in PROOF.md: E = 2G - (number of ordered pairs?) ... just print the differences
for G, NG in ((2, 700), (3, 140), (4, 50)):
    m = usp(G, range(1, 2 * G), NG); print('USp(%d) deviations E - 2G for n < 2G:' % (2 * G), {n: round(v - 2 * G, 4) for n, v in m.items()})
