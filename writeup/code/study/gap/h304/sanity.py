import sys; sys.path.insert(0, ".")
from vlib import *
Y = 10**8; X = isqrt(Y)
for x0 in (X, X + X//3, 2*X):
    l = ell_of(Y, x0); M = Mop(l); p = piece(Y, x0, M)
    r = reconstruct_F(Y, p); r2 = reconstruct_F(Y, p, p["Delta"] + 2)
    print("x0=%d l=%d M=%d |S|=%d inter=%d Delta=%d F=%d recon==F:%s shift=%s"
          % (x0, l, M, p["absS"], p["inter"], p["Delta"], p["F"], r == p["F"], r2 - r))
