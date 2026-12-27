"""P5 corrected: u is the RESCALED residue M*r/D in [0,1) for t in S_-, which is what makes
   335's centred sums O(1). Verified by reproducing 337's own figures first."""
import sys, random, json, statistics as st, math
from fractions import Fraction
sys.path.insert(0, '.')
from grid import piece, sets_first_piece, forced_T

def Q(Y, side='-', drop_forced=True):
    x0, c, l, M, Sm, Sp = sets_first_piece(Y)
    T = forced_T(Y) if drop_forced else 0
    pts = Sm if side == '-' else Sp
    rest = [(t, r, D) for (t, r, D) in pts if t >= T]
    if len(rest) < 8: return None, len(rest)
    if side == '-': s = sum(Fraction(M*r, D) - Fraction(1, 2) for _, r, D in rest)
    else:           s = sum(Fraction(M*(D-r), D) - Fraction(1, 2) for _, r, D in rest)
    return abs(float(s)) / math.sqrt(len(rest)/12.0), len(rest)

print('--- reproduction of 337 (Y = x0^2+1, 10^k): its Q- was 0.236, 0.355, 0.234 ---')
for x0 in (10**6, 10**7, 10**8):
    q, n = Q(x0*x0 + 1, '-')
    print('  x0=%-12d Q- = %.4f  (n=%d)' % (x0, q, n))

random.seed(20261227)
print()
print('%-22s %8s %9s %8s %6s' % ('Y', 'c/x0', 'g/thr', 'Q-', 'n'))
qs, rows = [], []
for _ in range(11):
    x0 = random.randrange(3*10**5, 10**6)
    c  = random.randrange(int(0.3*x0), int(1.7*x0))
    Y  = x0*x0 + c
    x0b, cb, l, M = piece(Y)
    g = min(abs(cb - j*x0b) for j in range(0, 3)); thr = x0b // M
    q, n = Q(Y, '-')
    if q is None: continue
    rows.append(['rand c/x0=%.2f' % (cb/x0b), cb/x0b, g/thr, q, n]); qs.append(q)
    print('%-22s %8.4f %9.4f %8.4f %6d' % tuple(rows[-1]))
json.dump(rows, open('q2.json', 'w'), indent=1)
m = st.median(qs)
print()
print('generic-c median Q- = %.4f over %d draws (half-normal median 0.674)' % (m, len(qs)))
print('registered band [0.45, 1.10]:', 'HOLDS' if 0.45 <= m <= 1.10 else 'FAILS')
