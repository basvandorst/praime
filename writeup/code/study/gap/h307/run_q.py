"""P5: 337's Q at generic c (where by D3/g there is no forced interval)."""
import sys, random, json, statistics as st
sys.path.insert(0, '.')
from grid import Qstat, piece

random.seed(20261227)
print('%-24s %8s %8s %8s %6s' % ('Y', 'c/x0', 'g/thr', 'Q-', 'n'))
rows = []
# 337's own design, for reproduction: Y = x0^2 + 1, x0 = 10^k / prime / 2p
for x0 in (10**6, 10**7, 10**8):
    Y = x0*x0 + 1
    q, n = Qstat(Y, '-')
    rows.append(['x0=10^%d, c=1' % len(str(x0)[1:]), 0.0, 0.0, q, n])
    print('%-24s %8.4f %8.4f %8.4f %6d' % (rows[-1][0], 0.0, 0.0, q, n))
# generic c
qs = []
for _ in range(11):
    x0 = random.randrange(3*10**5, 10**6)
    c  = random.randrange(int(0.3*x0), int(1.7*x0))
    Y  = x0*x0 + c
    x0b, cb, l, M = piece(Y)
    g = min(abs(cb - j*x0b) for j in range(0, 3)); thr = x0b // M
    q, n = Qstat(Y, '-')
    if q is None:
        print('%-24s %8.4f %8.4f %8s %6d' % ('rand', cb/x0b, g/thr, 'too few', n)); continue
    rows.append(['rand c/x0=%.2f' % (cb/x0b), cb/x0b, g/thr, q, n])
    qs.append(q)
    print('%-24s %8.4f %8.4f %8.4f %6d' % (rows[-1][0], cb/x0b, g/thr, q, n))
json.dump(rows, open('q.json', 'w'), indent=1)
print()
print('generic-c median Q- = %.4f over %d draws  (half-normal median 0.674)' % (st.median(qs), len(qs)))
print('registered band [0.45, 1.10]:', 'HOLDS' if 0.45 <= st.median(qs) <= 1.10 else 'FAILS')
