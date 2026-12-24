# Referee report on KNOTS 9oo–9vv (loops 135–145), own code

Files: `indep_pair.py` / `indep_pair.log` (independent recomputation of the per-class pair terms: Legendre symbols by Euler's criterion, own squarefree sieve), `indep_thm9.py` / `indep_thm9.log` (Theorem 9 and its Mellin factor at 30 digits, own derivation), `apply_fixes.py` (text corrections; to be run from the repo root by the main session).

## Confirmed

1. **Kernel-unit normalisation** is the same in z_mod8, z_psi, z_even, z_halfV, z_twoscale: pair sum weighted by $\Phi_4(k/M)$ over odd squarefree $k$, divided by $\mathrm{Den} = \sum\Phi_4$ over the same $k$ and by (ordered pairs)$/x_c$. z_twoscale uses the exact pair count under bootstrap multiplicity, the others $N_a(N_a - 1)$; the difference is $O(1/N)$ and touches only the s.e.
2. **Pair terms recomputed independently**, cell $[60000, 90000)$, classes $1$ and $5 \bmod 8$: $\lambda = 1$: $-3.334, -0.585, -0.412$, $D = -0.774$; $\lambda = 4$: $-0.884, -0.782, +0.613$, $D = -0.723$. Identical to z_mod8 and z_psi to the third decimal.
3. **Theorem 9** rederived in two lines (functional equation of the even primitive $\chi_{pp'}$, then the 2-adic sieve $B(L') = O(L') + sB(2L')$ on both sides) and checked on 8 pairs at three scales, mixed and same-class, at 30 digits: worst relative difference $3.6\cdot10^{-27}$. **Mellin factor** $(1 - s2^u)/(1 - s2^{-u-1})$ confirmed numerically for $s = \pm1$ at three $u$ (the prefactor $L/2$ shifts $u \to u + 1$).
4. **9vv identities** $X_{oo}, X_{ee}, X_{oe}$: algebra correct (the $S_kE_k$ diagonal is $P^{(1)}_k - P^{(5)}_k$, handled exactly in `analyze.py`); the plateaus $-1, -1, 0$ follow from the core-1 values $-2, 0$. Pulls in the 9vv table recomputed from the verdict log (worst $0.85$; signs $13.0, 7.4, 5.8$ s.e.). 9pp power statements ($5.6$ and $3.5$ s.e.) recomputed.
5. **Bootstrap baselines**: the 16-group multinomial bootstrap scales the diagonal by $\sum m_g^2N_g/N$ and the pair count by the resampled $N_a$; correct to $O(1/N)$. With 16 groups the s.e. are coarse, but all transfer pulls are small, so the errors are, if anything, conservative.
6. **Registration order**: every PREDICTION.txt precedes the first test computation in the scratch timestamps (z_mod8 17:35:16 vs 17:35:49; z_onemap 17:22:10 vs 17:43; z_halfV 17:38:04 vs 17:41; z_mixed 18:21 vs 18:23; z_twoscale 18:34:18 vs 18:35:10; z_psi 18:58:54 vs 19:02; z_crossF 18:20:09 vs 18:48; z_even 19:16:25 vs 19:18:53; z_rational 19:26:46 vs 19:27:35). z_crossF's $\times 2.924$ rescaling of the subsampled lattice is correct ($F \propto N_{\rm cell}$ at fixed $x_c$: $N_iN_j$ pair terms divided by $\sqrt{N_iN_j}$) and was declared; fresh A at full density needed none, consistent with $N_{\rm cell}/x_c \propto 1/\log x_c$.
7. 9rr's competing predictions ($-3.3$ vs $-8.4$, $-0.078$ vs $-0.20$) follow from $(N - 1)/x_c = 0.0172$ (9oo cell $[16000, 32000)$) against $0.00674$.

## Errors found (fixed by `apply_fixes.py`)

1. **9tt tally**: 33 clauses were registered (A 21, B1 2, B2 3, B3 6, C 1); 29 pass, 4 fail. The note says "25 of 29" (B2 and C left out of both totals). Also in PLAN loop 142 and z_psi/RESULT.md.
2. **9rr (A)**: the registered clause also bounded the $\lambda = 1$ residual by $0.9$; the measured $0.99$ fails it (z_halfV/RESULT.md records the marginal fail, the note dropped it). "Five passes, one fail" becomes "five passes, two fails".
3. **9qq tally**: 20 checks (A 6, B 6, B$'$ 3, C 1, D 4), 18 pass, 2 fail; the note says 15 passes.
4. **Clock labels** against commit times: 9oo 21:10 $\to$ 17:24; 9ee addendum 21:30 $\to$ 17:30; 9pp 18:30 $\to$ 18:13; 9qq 18:35 $\to$ 18:13; 9rr 18:35 $\to$ 18:17; 9uu 19:30 $\to$ 19:25 (it was labelled later than 9vv). Same in PLAN.

## Judgement on the score reasons

The 90 (9ss) rests on Theorem 9, now independently proved and checked, plus registered consequences with power; the 91 (9vv) on an elementary identity plus a 17/17 transfer with signs at $6$–$13$ s.e. Both hold. Caveat to keep stated: the near-field values themselves (the free half of $V$) are measured, not derived; the derived content is the plateaus and the inter-scale relations.
