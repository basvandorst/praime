import sys, math, numpy as np
sys.argv = ['x', '1e7', '1']
exec(open('hullmodel.py').read().split('# ---------- Pbar(lambda) on a grid')[0])
rng = np.random.default_rng(1)
def f_brute(lam, s, phi, n, NT=20000):
    th = (np.arange(NT) + 0.5) / NT
    first = np.zeros(NT, bool); edge = np.zeros(NT, bool)
    for j in range(60):
        d = j + phi; W = math.sqrt(8 * d / lam + (d / n) ** 2)
        pos = (th + j * s)
        cnt = np.floor(-pos + W / 2) - np.ceil(-pos - W / 2) + 1
        ne = cnt >= 1; two = cnt >= 2
        edge |= ne & ~first & two; first |= ne
        if first.all(): break
    return edge.mean()
worst = 0
for _ in range(300):
    lam = math.exp(rng.uniform(math.log(0.05), math.log(40))); s = rng.random(); phi = rng.random(); n = 500
    a = f_exact(lam, s, phi, n); b = f_brute(lam, s, phi, n)
    worst = max(worst, abs(a - b))
print('f_exact vs brute max diff', worst)
# fbar vs s-average of f_exact
worst = 0
for _ in range(40):
    lam = math.exp(rng.uniform(math.log(0.3), math.log(40))); phi = rng.random()
    sg = (np.arange(4000) + 0.5) / 4000
    a = np.mean([f_exact(lam, s, phi, None) for s in sg]); b = fbar_batch([lam], [phi])[0]
    worst = max(worst, abs(a - b))
print('fbar vs s-avg max diff', worst)
