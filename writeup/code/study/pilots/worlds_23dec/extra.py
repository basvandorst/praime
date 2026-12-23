"""Pilot B extra runs: (a) shifts of the primes > 30 only (test of b = 1/(4-2a)); (b) spectrum of E; (c) greedy worlds at 1e7."""
import sys, time, numpy as np; sys.path.insert(0, '.'); from lib import *
t0 = time.time(); X = 1e6; P = real_primes(X); rng = np.random.default_rng(7)
def Aprod(P, Q): return float(np.exp(np.sum(np.log1p(-1 / P) - np.log1p(-1 / Q))))
print('(a) primes > 30 shifted by sigma p^a u; windows from 1e4; prediction b = 1/(4-2a)')
for a, sg in ((-1.0, 10.0), (0.0, 0.3), (0.5, 0.1)):
    bs = []
    for rep in range(3):
        Q = P.copy(); m = P > 30; Q[m] += sg * P[m]**a * rng.uniform(-1, 1, m.sum()); S = gen_integers(Q, X); A = Aprod(P, Q)
        hi, lw = int_error(S, A); W = windows(S, 0.5 * (hi + lw), lo=1e4); bs.append(slope(W, 1)[0])
    print('   a=%g sigma=%g: b_rms (3 draws) %s  mean %.3f  pred %.3f | last draw D rms by window: %s' % (a, sg, np.round(bs, 3), np.mean(bs), 1 / (4 - 2 * a), ' '.join('%.3g' % w[1] for w in W)), flush=True)

def spectrum(primes, X, gmax=120.0, th=0.5):
    x, E = psi_error(primes, X, npts=60000, lo=1e3); u = np.log(x); f = E * np.exp(-th * u)
    w = np.hanning(u.size); g = np.arange(0.5, gmax, 0.1)
    F = np.array([abs(np.sum(w * f * np.exp(-1j * gg * u))) for gg in g]) / w.sum()
    pk = [i for i in range(1, g.size - 1) if F[i] > F[i - 1] and F[i] > F[i + 1]]
    pk.sort(key=lambda i: -F[i]); return [(g[i], F[i]) for i in pk[:6]]
print('(b) strongest lines of E(x)/sqrt(x) in ln x on [1e3,1e6] (ordinate, amplitude)')
m = P <= 100; rng2 = np.random.default_rng(20261223)
for name, seed, A, t in (('real primes', [], 1., 1.), ('greedy t=0.99', [], 1., .99), ('greedy t=0.9', [], 1., .9), ('greedy t=0.5', [], 1., .5), ('greedy seed [2.1]', [2.1], 1., 1.), ('greedy seed [2,3.3]', [2., 3.3], 1., 1.), ('greedy seed [..,11.5]', [2., 3., 5., 7., 11.5], 1., 1.)):
    Q, S = greedy(seed, A, t, X)
    print('   %-22s %s' % (name, ' '.join('%.1f:%.2f' % p for p in spectrum(Q, X))), flush=True)
print('(c) greedy worlds at X = 1e7: mean of D by window against (ln x)/2 - t')
X = 1e7
for name, seed, A, t in (('greedy t=0.5', [], 1., .5), ('greedy t=0.99', [], 1., .99)):
    Q, S = greedy(seed, A, t, X)
    r = report(name + ' X=1e7', Q, S, A, X)
    print('   x       : ' + ' '.join('%8.0f' % w[0] for w in r['W']))
    print('   D mean  : ' + ' '.join('%8.2f' % w[3] for w in r['W']))
    print('   D rms   : ' + ' '.join('%8.2f' % w[1] for w in r['W']))
    print('   D sup   : ' + ' '.join('%8.2f' % w[2] for w in r['Wm']))
    print('   lnx/2-t : ' + ' '.join('%8.2f' % (math.log(w[0]) / 2 - t) for w in r['W']))
    print('   E rms/sqrt(x): ' + ' '.join('%8.2f' % (w[1] / math.sqrt(w[0])) for w in r['WE']))
    S2 = S[S <= 3e6]; del S
    z = [w for w in find_zeros(S2, A, Xscan=1e5) if w[1] < 0.02]
    print('   zeros (integers <= 3e6): ' + ', '.join('%.4f+%.4fi(%.0e)' % (w[0].real, w[0].imag, w[1]) for w in z), ' t=%.0fs' % (time.time() - t0), flush=True)
