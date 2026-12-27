"""h294 validation: recompute the headline numbers from scratch, in pure Python integers
and floats, with no numpy and no reuse of pairs.py/control.py/price.py."""
import sys, os, math, random
_D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_D, '..', 'h280'))
from passlib import block_passages

Y = 1112743072          # first main-scale Y (seed 29400); R6 rho_s = -0.1956, z = -4.12
d = block_passages(Y, 1.0)
# rebuild the narrow list as plain Python tuples
P = []
for i in range(d['npass']):
    if bool(d['narrow'][i]):
        P.append((int(d['k'][i]), int(d['n'][i]), int(d['j'][i]), float(d['B'][i]), float(d['xc'][i])))
N = len(P)
print("narrow passages:", N)

# R6: consecutive in x, sign product, pure Python
P.sort(key=lambda t: t[4])
sg = [1 if t[3] > 0 else (-1 if t[3] < 0 else 0) for t in P]
print("zero signs:", sg.count(0))
r6 = sum(sg[i]*sg[i+1] for i in range(N-1)) / (N-1)
print("R6 rho_s (pure Python) = %.6f   over %d pairs" % (r6, N-1))

# R3: Farey neighbours, exact integer test, pure Python
cnt = 0; tot = 0; xadj = 0
rank = {id(t): r for r, t in enumerate(P)}
for a in range(N):
    ka, na, ja, Ba, xa = P[a]
    for b in range(a+1, N):
        kb, nb, jb, Bb, xb = P[b]
        if ka != kb and abs(ka*jb - kb*ja) == 1:
            tot += 1
            cnt += sg[a]*sg[b]
            if abs(a-b) <= 5: xadj += 1
print("R3 rho_s (pure Python, exact integer |k j' - k' j| = 1) = %.6f over %d pairs"
      % (cnt/tot, tot))
print("R3 x-adjacent fraction = %.4f" % (xadj/tot))

# null sd sanity: under a sign permutation the R6 statistic has sd ~ 1/sqrt(n_pairs)
print("1/sqrt(n_pairs) for R6 = %.4f   (observed null sd was 0.1956/4.12 = %.4f)"
      % (1/math.sqrt(N-1), 0.1956/4.12))

# the price, recomputed by hand
for nm, rho, nu in (("R6", r6, 2.0), ("R3", cnt/tot, 2.0*tot/N)):
    print("%s: rho=%+.4f nu=%.3f  1+rho*nu=%.4f  amplitude factor %.4f  rho for zero = %+.4f"
          % (nm, rho, nu, 1+rho*nu, math.sqrt(abs(1+rho*nu)), -1/nu))

# direct check of the variance identity on the real data: Var(sum) vs N sigma^2 (1+rho nu)
s = sum(t[3] for t in P); ss = sum(t[3]**2 for t in P)
pairsum = 2*sum(P[i][3]*P[i+1][3] for i in range(N-1))
print("\nidentity check: (sum B)^2 = %.4f ;  sum B^2 + 2*sum_{adjacent} B B' + rest" % (s*s))
print("  sum B^2 = %.4f ; 2*sum_adjacent = %.4f ; so adjacent pairs remove %.1f%% of sum B^2"
      % (ss, pairsum, -100*pairsum/ss))
