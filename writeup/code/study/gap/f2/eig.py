# n-direction spectrum: F_n(c) = q^(n-m) + sum_alpha coef_c(alpha) alpha^n.  How many alpha does ONE class see?
import sys, numpy as np, itertools; from lib import *
from collections import defaultdict
for q, m in [(3,2),(5,2),(7,2),(5,3),(7,3),(5,4),(7,4)]:
    fam = family(q, m); z = np.exp(2j*np.pi/q)
    groups = defaultdict(list)                      # distinct eigenvalue -> list of u (with multiplicity)
    nroots = 0
    for u, (d, rs) in fam.items():
        for a in rs:
            nroots += 1; groups[(round(a.real, 5), round(a.imag, 5))].append(u)
    D = len(groups)
    # coefficient of alpha in F_n(c): -q^-m sum_{u in group} zeta^{-u.c}; as array over c via one FFT per group
    cnt = np.zeros((q,)*m, dtype=int)
    for us in groups.values():
        ind = np.zeros((q,)*m)
        for u in us: ind[u] += 1
        cnt += (np.abs(np.fft.fftn(ind)) > 1e-7)
    # distinct value-sequences over c (n = m..m+5) and their number
    seqs = np.stack([np.round(Fn(fam, q, m, n)).astype(np.int64).ravel() for n in range(m, m+2*q+1)], 1)
    nseq = len({tuple(s) for s in seqs})
    per_n = [len(set(seqs[:, i])) for i in range(seqs.shape[1])]
    print("q=%d m=%d  curves %d  roots with mult %d  distinct eigenvalues D=%d | per class: min %d median %d max %d of D | distinct sequences over c: %d of %d ; distinct values at n=m..: %s"
          %(q, m, q**m, nroots, D, cnt.min(), int(np.median(cnt)), cnt.max(), nseq, q**m, per_n))
