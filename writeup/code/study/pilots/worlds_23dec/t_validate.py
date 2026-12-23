import sys, time, numpy as np; sys.path.insert(0, '.'); from lib import *
X = 1e6; t0 = time.time()
P = real_primes(X); S = gen_integers(P, X)
print('real primes: integers == 1..X:', S.size == int(X) and np.array_equal(S, np.arange(1, int(X) + 1)), time.time() - t0)
Pg, Sg = greedy([], 1.0, 1.0, X)
print('greedy(seed=[],A=1,t=1) == real primes:', Pg.size == P.size and np.array_equal(Pg, P), 'integers equal:', np.array_equal(Sg, S), time.time() - t0)
Pg, Sg = greedy([2.0, 3.0, 5.0], 1.0, 1.0, X)
print('greedy(seed=[2,3,5]) == real primes:', np.array_equal(Pg, P))
# brute-force check of gen_integers and greedy on a small odd system
import heapq
def brute(primes, X):
    out = [1.0]
    for p in primes:
        new = []
        for s in out:
            v = s * p
            while v <= X: new.append(v); v *= p
        out += new
    return np.sort(np.array(out))
rng = np.random.default_rng(1); Q = real_primes(3000); Q = Q + rng.uniform(-.4, .4, Q.size)
print('gen_integers vs brute (shifted primes, X=3000):', np.allclose(gen_integers(Q, 3000.), brute(Q, 3000.), rtol=1e-12, atol=0))
def greedy_brute(seed, A, t, X):
    pr = list(seed); S = brute(pr, X)
    while True:
        f = pr[-1]; cand = None
        j = np.searchsorted(S, f, 'right') - 1
        while j < S.size:
            nxt = S[j + 1] if j + 1 < S.size else np.inf
            q = (j + 1 + t) / A
            if q < nxt - 1e-9 / A: cand = max(q, f * (1 + 1e-15)); break
            j += 1
        if cand is None or cand > X: break
        pr.append(cand); S = brute(pr, X)
    return np.array(pr), S
for seed, A, t in (([2.1], 1., 1.), ([2., 3.3], 1., 1.), ([1.5], 1., .5), ([1.7], 1.3, 1.)):
    a, Sa = greedy(seed, A, t, 1000.); b, Sb = greedy_brute(seed, A, t, 1000.)
    print('greedy vs brute', seed, A, t, a.size, b.size, a.size == b.size and np.allclose(a, b, rtol=1e-11), Sa.size == Sb.size and np.allclose(Sa, Sb, rtol=1e-11), a[:9].round(4))
report('real primes', P, S, 1.0, X)
B = 1.1 * P; SB = gen_integers(B, X); c = fit_A(SB, X / 10)
report('bad: primes x 1.1 (A fitted)', B, SB, c[0], X)
print('time', time.time() - t0)
