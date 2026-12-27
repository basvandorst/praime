# h309 — can K'' be proved by counting pairs, and what is the 1.4?

Section 354. Registered 20:01:10 UTC (PREDICTION.txt, sha256 in REGISTERED.sha256) before any
measurement except P1's machinery check, which the directive required first. Verdict for the
open scales hashed in VERDICT_BEFORE_HELDOUT.txt before the held-out Y was drawn from seed
309_27122026.

## Answers

1. **Lemma PC**: sum_{m<=M}|T_m|^2 = sum_{x,x'} D_M(u_x-u_x') with D_M the Dirichlet-type kernel
   and D_M(0)=M, so the diagonal is exactly M|N|. Verified to 1.2e-13.
2. **The pair count cannot prove K''.** Pigeonhole forces Npair(1/M) >= |N|^2/M - |N|, measured at
   the equidistribution value to 1 %, so the absolute-value bound loses by |N|(1+ln M)/M -- derived
   and confirmed to 5e-7. This IS the large sieve; the directive's hope that a pair count is a
   weaker demand than well-spacing is false. Every proof of K'' must use cancellation in D_M.
3. **The 1.4 is 1 + off-diagonal**, reproducing 350's R to four digits from my own code, and it is
   a genuine excess over the exact null E|T_m|^2 = |N|.
4. **The excess is cross-passage, at d ~ 0.74 l ~ Y^(1/6)** (d*/l = 0.699, 0.751, 0.741, 0.761),
   where near-coincidences are 8-16x as dense as equidistribution. Not small d (P7, refuted), not
   k|d (mine, refuted), not the long passages (P8, the directive's candidate, refuted), not
   short-range in m (353).
5. **K'' survives**: dyadic constant 1.256-1.518 over ten Y from 1e8 to 1e13, perfect squares,
   square+1, highly composite and random alike; no growth in M at fixed Y, which resolves 350's
   confounded a=0.47 reading.

## Files

pl.py (own per-x machinery, validates against all five published passlib figures),
ident.py (Lemma PC identity, pair counts, L), main.py (R, OD, M-dependence, c_d),
mech.py (c_d profile, clo, long-passage trim), kdiv.py (the k|d test), fin.py (same/cross
passage split, structured Y, held out). json: ident, main, mech, kdiv, fin.

## Not mine

writeup/764.md and some writeup/code files were already modified in the tree before I started;
untouched. I stayed in h309 and touched no sibling folder.
