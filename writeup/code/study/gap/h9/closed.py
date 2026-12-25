# Closed form for F_L(c): F_L(c) = q^(L-k) [ND_L(c) - ND_{L-1}(c)],  ND_j(c) = #{C monic deg j : deg(G_c mod C) < k},
# G_c = x^n + sum_{i=k}^{n-1} c_i x^i (the class element with zero low part).  Derivation in DERIVATION.md.
# Brute force F_L(c) = sum over padded sequences of complexity exactly L of psi(-lambda.c - nxt).
import sys, itertools, numpy as np, collections, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h6')
from bm_form import bm_next
from core import all_monic_coeffs, code_to_class

def polymod(G, C, q):
    """G, C coefficient lists low->high, C monic; return G mod C (low->high, length deg C)."""
    G = list(G); dc = len(C) - 1
    for i in range(len(G) - 1, dc - 1, -1):
        coef = G[i] % q
        if coef:
            for t in range(dc + 1): G[i - dc + t] = (G[i - dc + t] - coef * C[t]) % q
    return [x % q for x in G[:dc]]

def ND(G, q, j, k):
    """#{C monic deg j : deg(G mod C) < k}"""
    if j == 0: return 1 if all(x == 0 for x in G[k:]) else 0  # C = 1: G mod 1 = 0 always -> deg < k: count 1
    cnt = 0
    for C in all_monic_coeffs(q, j):
        r = polymod(G, list(C), q)
        if all(x == 0 for x in r[k:]): cnt += 1
    return cnt

def brute_F(q, n, m):
    k = n - m; w = np.exp(2j*np.pi/q)
    lams = list(itertools.product(range(q), repeat=m))
    comp = []; nxt = []
    for lam in lams:
        full = [0]*n
        for idx, i in enumerate(range(n-1, n-m-1, -1)): full[i] = lam[idx]
        L, nx = bm_next(full, q); comp.append(L); nxt.append(nx)
    comp = np.array(comp); nxt = np.array(nxt); Larr = np.array(lams)
    codes = range(q**m); Cl = np.array([code_to_class(cd, q, m) for cd in codes])
    F = {}
    for L in range(k+1, n//2 + 1):
        sel = comp == L
        dots = (Cl @ Larr[sel].T) % q
        F[L] = (w ** ((-dots - nxt[sel][None, :]) % q)).sum(axis=1)
    return F, Cl

if __name__ == '__main__':
  tot_checks = 0; bad = 0; t0 = time.time()
  for (q, n, m) in [(2,6,4),(2,7,5),(2,8,6),(2,8,5),(2,9,7),(2,9,6),(3,6,4),(3,7,5),(3,8,6),(3,8,5),(3,9,7),(3,9,6),(5,6,4),(5,7,5)]:
      k = n - m
      F, Cl = brute_F(q, n, m)
      for code in range(q**m):
          c = Cl[code]  # (c_{n-1}, ..., c_{n-m}) i.e. c_1 .. c_m top-first
          G = [0]*(n+1); G[n] = 1
          for idx, i in enumerate(range(n-1, n-m-1, -1)): G[i] = int(c[idx])
          prev = None
          for L in range(k+1, n//2 + 1):
              ndL = ND(G, q, L, k); ndL1 = ND(G, q, L-1, k)
              pred = q**(L-k) * (ndL - ndL1)
              tot_checks += 1
              if abs(F[L][code] - pred) > 1e-6: bad += 1
      print("q n m", q, n, m, "k", k, "L range", k+1, "..", n//2, "checks so far", tot_checks, "mismatches", bad, "%.0fs" % (time.time()-t0), flush=True)
  print("TOTAL checks", tot_checks, "mismatches", bad)
