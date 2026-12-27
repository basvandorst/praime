"""P2: V/n^2 at the band top, exact rational via integer accumulation.
   V = n + 12 sum_{d<n}(n-d) B2({d*frac}), frac = c/x0^2 = beta-1, q = x0^2, p_d = (c*d) mod q.
   12(n-d)B2(p/q) = 2(n-d)(6p^2 - 6pq + q^2)/q^2."""
import sys, random, json, statistics as st
sys.path.insert(0, '.')
from grid import piece

def Vratio(Y):
    x0, c, l, M = piece(Y)
    q = x0*x0; n = l
    N = n * q * q
    for d in range(1, n):
        p = (c*d) % q
        N += 2*(n-d)*(6*p*p - 6*p*q + q*q)
    return N / (q*q) / (n*n), n, (q/c if c else float('inf'))

random.seed(20261227)
print('%-24s %8s %12s %12s %10s' % ('Y', 'c/x0', 'n=l', '1/||beta||', 'V/n^2'))
rows, gen = [], []
named = [('1e8 (c=0)', 10**8), ('1e10 (c=0)', 10**10), ('1e12 (c=0)', 10**12), ('1e12+1', 10**12+1)]
for lab, Y in named:
    v, n, inv = Vratio(Y)
    rows.append([lab, 0.0, n, inv, v])
    print('%-24s %8.4f %12d %12.3e %10.6f' % (lab, 0.0, n, inv, v))
for _ in range(13):
    x0 = random.randrange(3*10**5, 10**6)
    c  = random.randrange(int(0.3*x0), int(1.7*x0))
    Y  = x0*x0 + c
    x0b, cb, l, M = piece(Y)
    v, n, inv = Vratio(Y)
    rows.append(['rand c/x0=%.2f' % (cb/x0b), cb/x0b, n, inv, v]); gen.append(v)
    print('%-24s %8.4f %12d %12.3e %10.6f' % tuple(rows[-1]))
json.dump(rows, open('v.json', 'w'), indent=1)
m = st.median(gen)
print()
print('generic-c median V/n^2 = %.6f over %d draws; min %.6f' % (m, len(gen), min(gen)))
print('registered band [0.90, 1.00]:', 'HOLDS' if 0.90 <= m <= 1.00 else 'FAILS',
      '| any single < 0.50:', 'YES' if min(gen) < 0.5 else 'no')
