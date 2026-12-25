# Cluster (cell) sums for the pure-norm frequencies k sqrt(n), k = 1, disc.
# a_n = r2*(n) * cbar(lambda_n), lambda_n = n^{3/2}/R; cells = windows of n of length L = 2T/H (frequency width 1/H),
# A_c = sum_{n in cell} a_n e(R sqrt n).  Report S2 = sum_c |A_c|^2 against the trivial bound L * sum |a_n|^2
# (no cancellation) and against sum |a_n|^2 (random phases).  Windows H = T^{1/3} and H = T^{1/2}.
import numpy as np, json, sys
from math import gcd
rng = np.random.default_rng(7)
cb_l = np.array([0.5,1,2,3,5]); cb_v = np.array([0.1182,0.1975,0.1903,0.1227,0.0474])
def r2star(Nmax):
    r = np.zeros(Nmax+1, np.int64)
    X = int(Nmax**0.5)+1
    x = np.arange(1, X+1)
    for a in range(1, X+1):
        b = x; n = a*a + b*b; ok = n <= Nmax
        b = b[ok]; n = n[ok]
        g = np.gcd(a, b); m = g == 1
        np.add.at(r, n[m], 1)
    return r*4  # (a,b) with a,b>=1 counted once per ordered pair -> 4 sign choices; axis vectors omitted (n=1)
res = {}
for T in [50, 100, 200, 400]:
    N0, N1 = T*T, 4*T*T
    r2 = r2star(N1)
    n = np.arange(N0, N1+1); w = r2[N0:N1+1]
    for u in [1.0, 1.37, 1.9]:
        R = u*T**3
        lam = n**1.5/R
        cb = np.interp(lam, cb_l, cb_v)
        a = w*cb
        ph = np.exp(2j*np.pi*((R*np.sqrt(n)) % 1.0))
        for Hexp in [1/3, 1/2]:
            H = T**Hexp; L = max(2, int(2*T/H))
            ncell = len(n)//L
            A = (a[:ncell*L]*ph[:ncell*L]).reshape(ncell, L).sum(1)
            S2 = float((np.abs(A)**2).sum()); diag = float((a[:ncell*L]**2).sum())
            key = f"T={T} u={u} Hexp={Hexp:.2f}"
            res[key] = dict(L=L, ncell=ncell, S2=S2, diag=diag, triv=L*diag, ratio_triv=S2/(L*diag), ratio_diag=S2/diag)
            print(f"{key}: L={L} cells={ncell} S2/triv={S2/(L*diag):.4f} S2/diag={S2/diag:.2f}")
json.dump(res, open('cell_sums.json','w'), indent=1)
