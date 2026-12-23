"""Pilot B main run.  Usage: python3 run_all.py [X]   (default 1e6).  Writes rows.json."""
import sys, time, json, numpy as np; sys.path.insert(0, '.'); from lib import *
X = float(sys.argv[1]) if len(sys.argv) > 1 else 1e6
t0 = time.time(); rows = []
P = real_primes(X); rng = np.random.default_rng(20261223)

def explained(primes, zeros, X):
    """share of the variance of E(x)/x^(1/2) on [1e3, X] removed by -sum 2 Re x^rho/rho over the zeros found"""
    x, E = psi_error(primes, X, npts=4000, lo=1e3)
    M = np.zeros_like(x)
    for z, err in zeros:
        if z.imag > 1e-6: M -= 2 * (x**z / z).real
        else: M -= (x**z.real / z.real)
    w = 1 / np.sqrt(x)
    return 1 - np.mean(((E - M) * w)**2) / np.mean((E * w)**2)

def run(name, primes, S, A, zeros=False, show=False):
    r = report(name, primes, S, A, X)
    row = dict(name=name, A=A, pi=int(primes.size), b=r['b'], bse=r['bse'], bsup=r['bsup'], theta=r['theta'], thse=r['thse'], thvar=r['thvar'],
               Drms=[(float(w[0]), float(w[1])) for w in r['W']], Dsup=[(float(w[0]), float(w[2])) for w in r['Wm']],
               Erel=float(r['WE'][-1, 1] / math.sqrt(r['WE'][-1, 0])))
    if show:
        print('   D rms by window: ' + ' '.join('%.3g' % w[1] for w in r['W']))
        print('   D sup by window: ' + ' '.join('%.3g' % w[2] for w in r['Wm']))
    if zeros:
        z = [w for w in find_zeros(S, A) if w[1] < 0.02]
        rz, _ = real_zero(S, A)
        z = [(complex(b, 0), 0.0) for b in rz] + z
        row['zeros'] = [(w[0].real, w[0].imag, w[1]) for w in z]
        row['explained'] = float(explained(primes, z, X)) if z else 0.0
        print('   zeros of zeta_B (Re, Im, +-): ' + ', '.join('%.3f+%.3fi(%.0e)' % (w[0].real, w[0].imag, w[1]) for w in z) +
              ' | share of E variance explained by them: %.3f' % row['explained'])
    rows.append(row); print('   t=%.0fs' % (time.time() - t0), flush=True)

def Aprod(P, Q): return float(np.exp(np.sum(np.log1p(-1 / P) - np.log1p(-1 / Q))))

# 0. controls
S = gen_integers(P, X); run('real primes', P, S, 1.0, zeros=True)
B = 1.1 * P; SB = gen_integers(B, X); run('bad: all primes x 1.1 (A fitted)', B, SB, float(fit_A(SB, X / 10)[0]))
Q, lnA, lnAt, nd, na, mx = planted(P, X); SQ = gen_integers(Q, X)
run('planted zero 0.75+5i', Q, SQ, math.exp(lnA + lnAt), zeros=True)

# (i) independent random shifts  p -> p + sigma p^a u,  u uniform(-1,1)
for a, sg in ((-1.0, 0.6), (0.0, 0.3), (0.25, 0.3), (0.5, 0.3), (0.75, 0.2), (1.0, 0.05)):
    Q = P + sg * P**a * rng.uniform(-1, 1, P.size); SQ = gen_integers(Q, X)
    run('(i) random a=%g sigma=%g  [pred b=%.3f]' % (a, sg, 1 / (4 - 2 * a)), Q, SQ, Aprod(P, Q), zeros=(a == 0.5), show=True)

# (ii) primes <= 100 moved (sigma 0.3), then (a) real primes above, (b) greedy re-tuning above
m = P <= 100; Qs = P[m] + 0.3 * rng.uniform(-1, 1, m.sum()); A2 = Aprod(P[m], Qs)
Q = np.concatenate((Qs, P[~m])); SQ = gen_integers(Q, X)
run('(ii-a) 25 primes moved, rest real', Q, SQ, A2, zeros=True, show=True)
Q, SQ = greedy(Qs.tolist(), A2, 1.0, X); run('(ii-b) 25 primes moved, rest greedy (A product, t=1)', Q, SQ, A2, zeros=True, show=True)
Q, SQ = greedy(Qs.tolist(), 1.0, 1.0, X); run('(ii-c) 25 primes moved, rest greedy (A=1, t=1)', Q, SQ, 1.0, show=True)

# (iii) greedy alternative worlds
seed997 = [p if p != 997 else 997.5 for p in P[P <= 1000].tolist()]
for name, seed, A, t, zz in (('(iii) greedy odd world A=1/2 t=1/2 (exact)', [], 0.5, 0.5, False),
                             ('(iii) greedy seed [] A=1 t=0.99', [], 1.0, 0.99, True),
                             ('(iii) greedy seed [] A=1 t=0.9', [], 1.0, 0.9, False),
                             ('(iii) greedy seed [] A=1 t=0.5', [], 1.0, 0.5, True),
                             ('(iii) greedy seed [2.1] A=1 t=1', [2.1], 1.0, 1.0, True),
                             ('(iii) greedy seed [2.1] A=0.9545 t=1', [2.1], 0.5 / (1 - 1 / 2.1), 1.0, False),
                             ('(iii) greedy seed [2,3.3] A=1 t=1', [2., 3.3], 1.0, 1.0, True),
                             ('(iii) greedy seed [2,3,5,7,11.5] A=1 t=1', [2., 3., 5., 7., 11.5], 1.0, 1.0, True),
                             ('(iii) greedy seed real<=1000, 997->997.5', seed997, 1.0, 1.0, True)):
    Q, SQ = greedy(seed, A, t, X); run(name, Q, SQ, A, zeros=zz, show=True)
    print('   first primes: ' + ' '.join('%.4g' % q for q in Q[:16]))
json.dump(rows, open('rows_%g.json' % X, 'w'))
print('total time %.0fs' % (time.time() - t0))
