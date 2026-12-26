# gapH150: profile tables with lambda <= 40 at 1e9 and 1e10 (h144 built lambda <= 8 there), so that Q_model covers Q_full.
import sys, math, time, numpy as np, common
from common import *
Y0 = int(float(sys.argv[1])); CP = 0.692543094
t0 = time.time(); Q, Pp, Nn, S, n_max = directions(Y0); phi0, lam0 = phases(Y0, Nn)
F, M = profile_tables(lam0, S, Nn); kap = CP * (lam0 / 2) ** (1 / 3)
np.savez_compressed(f"tables40_{Y0}.npz", Q=Q, Pp=Pp, Nn=Nn, S=S, F=F, M=M, kap=kap)
print(f"Y0={Y0:.0e} D={len(Q)} n_max={n_max} tables {time.time()-t0:.0f}s")
