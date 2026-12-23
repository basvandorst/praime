import sys, time, numpy as np; sys.path.insert(0, '.'); from lib import *
X = 1e6; t0 = time.time()
for seed, A, t in (([2.1], 1., 1.), ([2., 3.3], 1., 1.), ([], 1., .5), ([], 1.3, 1.), ([2.,3.,5.,7.,11.5],1.,1.)):
    P, S = greedy(seed, A, t, X)
    r = report('greedy seed=%s A=%g t=%g' % (seed, A, t), P, S, A, X)
    print('  first primes', P[:14].round(3))
    print('  window x, D mean, D rms, sup|D|, pi_B in window:')
    for w, wm in zip(r['W'], r['Wm']):
        print('   %9.0f  %9.2f %9.2f %9.2f  %6d' % (w[0], w[3], w[1], wm[2], ((P >= w[0]/2**.5) & (P < w[0]*2**.5)).sum()))
    print('  time', time.time() - t0, flush=True)
