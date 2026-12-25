# Independent check of "one class sees every eigenvalue" (q = 3, m = 2: D = 4 non-trivial + the trivial one = 5):
# direct enumeration of F_n(c), n = 1..9, no characters; the 5x5 Hankel matrix of the sequence must be nonsingular.
import numpy as np, sympy as sp; from lib import hist
q, m = 3, 2
H = [hist(q, n, m) for n in range(1, 10)]
ok = 0
for c in np.ndindex(q, q):
    seq = [int(h[c]) for h in H]
    M = sp.Matrix(5, 5, lambda i, j: seq[i+j])
    ok += M.det() != 0
print("q=3 m=2: classes with Hankel(5) nonsingular (recurrence order >= 5):", ok, "of", q*q)
