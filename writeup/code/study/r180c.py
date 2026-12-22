"""Finite-lambda term of the gap information from the conditioned law alone (no data): I_law(lambda) - I_inf for the
primes (step 2) at order 1 and order 2, with G = 10 lambda, against round 70's fit (0.43 + 0.142 ln lambda)/lambda and
the discrete leading-order law. usage: R180_ORDER=1 python3 r180c.py 20 30 50 ...  (lambda values)"""
import os, sys, json, time, math
import numpy as np
os.environ.setdefault('R180_ORDER', '1')
import r180, r178

I_INF = 0.26965
out = os.path.join(r180.OUT, 'r180c_o%s.json' % r180.ORDER)
res = json.load(open(out)) if os.path.exists(out) else {}
for lam in map(float, sys.argv[1:]):
    G = int(10 * lam) // 2 * 2; t = time.time()
    I, mass = r180.joint_cond1(lam, 2, G)
    Id = r180.discrete(lam, 2, G)
    res['lam%g' % lam] = {'lambda': lam, 'G': G, 'I_law': I, 'mass': mass, 'I_discrete': Id, 'excess_law': I - I_INF,
                          'excess_discrete': Id - I_INF, 'fit70': (0.43 + 0.142 * math.log(lam)) / lam, 'secs': round(time.time() - t)}
    r = res['lam%g' % lam]
    print('lambda %5.1f order %s: I_law - I_inf %+.5f (mass %.4f), discrete %+.5f, round-70 fit %+.5f, lambda*(law-discrete) %.4f, %d s'
          % (lam, r180.ORDER, r['excess_law'], mass, r['excess_discrete'], r['fit70'], lam * (I - Id), r['secs']), flush=True)
    json.dump(res, open(out, 'w'), indent=1)
