# Corrections to THEOREM.md from referee X3 (2026-12-17, 08:56 UTC). THEOREM.md itself is left unchanged.

1. Theorem 1 (residue form) is false as stated: the residue sum must run over infinity and all zeros of R
   (all poles of B F'/F dt other than the roots of F). Counterexample to the literal statement: q = 2, L = x^3,
   F = t + 1 (B = 1, missing term k B(inf)). The proof gives the corrected form.
2. Corollary S: the even-d vanishing and the odd-d generating function Z_R(u^2)/E(u) hold only for F coprime to R.
   Over all F they fail (L = x^6 + x^3: k = 3, 4 sums are -2, +2 over all F, 0, 0 over F coprime to t).
3. Refinement (d) and TB (i) => (ii): add the dlog lemma (h_pi != 0 implies F = 1 + c pi^j, j the top odd pole order,
   makes chi o ell o dlog nontrivial).
4. Corollary I: c = d(d-1)/|N| or 2d(d-1)/|N| is correct, but the list "2, or d-1" is incomplete: dihedral monodromy
   with d = 1 mod 4 gives (d-1)/2 (Dickson D_13: c = 6, D_17: c = 8), C_d x| C_k gives (d-1)/k or 2(d-1)/k,
   PSL(n, q') Singer normalizers give (d-1)/n. The A_d case only makes sense for odd d.
5. Coprimality gcd(F, R) = 1 is essential: without it the sign is not a function of (deg, s, F mod R^2) (34/40 L).
Verdicts: Theorem 2 and refinements (a)-(c) PROVED; (d), TB PROVED with the one-line lemma; GL_q, AL_q, S (with
gcd), I (formula), Theorem 3 PROVED. Independent tests: 6,440 L over F_2, F_4, F_8, F_16, 0 failures.

Addendum (X9, 2026-12-17 ~10:45 UTC):
6. Sharp Corollary S: the Euler factor at infinity is (1 - chi(b0) u), not (1 - u), when b1 = 0; no factor when b1 != 0.
   chi(b0) = eps(1 + t R^2). Verified 40/40 L at q = 2 (seed 2026121791, k <= 12), 20/20 at q = 4. The k* formula,
   deg E = k* - 1 and the odd-d generating function Z_R(u^2)/E(u) are unaffected (only the degree was used).
7. Noncoprime F: exhaustive rerun gives 36/40 L where the sign is not a function of (deg F, s(F), F mod R^2), control
   (coprime F) 0/40 (x9_checks/m7_q2_seed2026121797.jsonl). X3's 34/40 was a sampled run.
Side observation, not registered: for odd d, chi(b0) = Jacobi symbol (q/d) in every case seen (Zolotarev heuristic).

Addendum (X11, 2026-12-17 ~10:53 UTC):
8. PROVED (x11_b0/PROOF.md): for odd d, chi(b0) = (q/d) = (2/d)^r (Jacobi symbol), independent of the coefficients of L
   (local roots at infinity are zeta^i sigma, Galois acts by i -> n i + c, Frobenius n = q, Zolotarev). Registered test
   90/90 (q = 2, 4, 8). Even d with l_{d-1} != 0: conjecture chi(b0) = chi(C(m,2) + [m odd] l_{d-2}/l_{d-1}^2), 90/90,
   unproved. a = 0: chi(b0) = lambda(L) (GL_q).
9. Qualification of item 6: the measurement chi(b0) = eps(1 + t R^2) needs a >= 1 (for a = 0, R is constant and the
   value is chi(b0 + b1/R^2)); X11's registered control C failed 63/90 for exactly this reason (post hoc).

Addendum (X12, 2026-12-17 ~11:01 UTC): X11's even-d Claim B PROVED (x12_b0even/PROOF.md): even d = 2m, l_{d-1} != 0:
   chi(b0) = (-1)^(r m/2) for m even, (-1)^(r(m-1)/2) chi(l_{d-2}/l_{d-1}^2) for m odd. Route: blocks of N = 2^(v+1)
   roots, Gallagher det-of-induced + transfer (even block size kills the block sign), PGL_2(F_Q) for m even, Schmid's
   Artin-Schreier symbol for m odd. Registered tests d = 16, 18, 20: 36/36; Lemma E 500/500. Referee X13: PROVED (one-line v(p) = 1 gap).
