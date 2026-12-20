# X24: second-order theory of the all-orders LOS heuristic (HLc)

Agent X24, 2026-12-18, 02:26 to about 04:10 UTC. Work directory /home/bas/tien-experimenten/nacht/x24_consec_theory. Code in src/, outputs in out/. Everything here is heuristic (it presupposes a uniform Hardy-Littlewood conjecture) unless it is called an identity. Numerical statements about singular series are about explicit arithmetic sums, not about prime data.

Notation as in LOS and PAPER_consec.md: q, a, b, phi = phi(q), gamma = q/phi, c = gamma/L (L = log y, local form), alpha = 1 - c, H = -gamma/log(alpha) = L - gamma/2 + O(1/L) (so alpha^{h phi/q} = e^{-h/H} exactly), kappa = c/alpha = e^{gamma/H} - 1, Lam = log H, LL = log L, s(t) = S_{q,0}({0,t}), U_h = {0 < t < h : (a+t,q) = 1}, delta = phi^2 N(a,b)/N - 1 (normalised over all cells, as X20/X21 do).

## 0. Summary of results

1. **Bug in the stored first-order constants (q = 7).** X20's `los.py` builds Dirichlet characters with a greedy generator search that is wrong whenever a later generator has a power that falls into the subgroup of the earlier ones without being 1. This happens for the moduli 7 and 16. For q = 7 it corrupts S_0^c(7,v) (v != 0) by up to 0.55 and c2(7;a,b) by up to 3.94. For q = 16 the S_0^c are wrong too, but c2 is unaffected (checked: max change 0.0000), so only q = 7 is affected. Correct S_0^c(7,v) were obtained two independent ways (explicit characters with generator 3; the direct sums sum_{t = v (7)} s(t) e^{-t/H} at H = 4000), which agree to 6e-4 (the size of the O(1/H) remainder). With the corrected constants (out/los_constants_fixed.json, src/los_fixed.py):
   * LOS1 for q = 7 has **0 of 36 wrong-sign cells** in every stored window (8 of 36 before). X20's registered rule R2 failed only because of this bug.
   * E_LOS1 (q = 7) against the data drops about five-fold: 1.47e-2 at 1e13, 7.50e-3 at 1e19 (was 6.9e-2 and 4.7e-2).
   * The pair-level share of the LOS1 -> HLc shift for q = 7 is 0.55 to 0.58, not 0.88 to 0.91 (X22's section 6 table).
   * X22's claim E2 ("LOS1's sign errors for q = 7 are a truncation artefact that PAIRinf corrects") is therefore wrong for q = 7: they were an implementation error. Its statements for q = 11 and 16 stand (their c2 are unchanged).
2. **Second-order structure.** Grouping the modified singular series S_{q,0} into connected (Ursell) blocks gives an exact reorganisation of LOS (2.11). Power counting shows that, to second order, HLc equals PAIR (blocks of size 2, linear) plus WICK (products of two disjoint size-2 blocks) plus T3 (one connected 3-point block, 4 types). This truncation ("SOE") reproduces the stored exact model values HLc113 with a residual that scales as (Lam/H)^3, confirming the power counting: 5.8e-7 to 4.5e-6 for q = 4 and 1.5e-4 to 1.6e-3 for q = 3, 5, 7, 8 (section 3).
3. **The (loglog y/log y)^2 coefficient in closed form** (conditional, section 4):
   **d1(q;a,b) = (3/4) c1(q;a,b) = (3/8)(1 - phi [a = b]),**
   so delta = c1 (LL/L)(1 + (3/4) LL/L) + c2/L + (d2 LL + d3)/L^2 + O((LL/L)^3).
   * The pair-level terms (linear and Wick) contribute exactly 0 to the leading log^2 (algebraic cancellation). d1 comes only from the connected 3-point terms.
   * It rests on a new constant: the anchored 3-point singular-series sum has leading term (3/8) theta_q^2 log^2 H in the class (0,0) mod q, theta_q = prod_{p|q}(1 - 1/p). For the full singular series this says **R_3(h) ~ (3/8) h log^2 h**, an explicit constant for the order of growth conjectured by Kuperberg (arXiv 2109.03767) and by LOS (their section 2). The 3/8 was identified numerically on Q = 1, 2, 4 and then confirmed by a registered test on Q = 3, 5, 6 (R-A, section 6).
4. **d2 and d3** (the LL/L^2 and 1/L^2 coefficients) were **not** obtained. Section 5 gives their exact composition and explains why the numerical route failed (fits over L <= 280 are ill-conditioned, with d3 ~ -7.5 d2). The 1/L^2 coefficient is moreover only defined up to the natural-boundary remainder of the pair sums: H (S_0(q,w;H) - asymptotic) wanders between -3.6 and +3.9 over H in [250, 4000] and does not settle to a constant (out/rho.json).
5. **Tail above z (item 2).** The correct tail to next order is Delta(PAIR + WICK + T3), evaluated with exact local factors for p > z. This defines HLc2 = SIEVE(z) + SOE(S_inf) - SOE(S_z). Section 7 gives the analytic estimate of what the pair-level tail misses. Numerically, HLc2 reduces the z = 23 -> 113 drift by 3 to 11 times (q = 7: 3.5e-4 -> 5.0e-5, where the pair-level tail gave no reduction at all) and the z = 71 -> 113 drift by 1.5 to 5 times, down to 4e-6 to 1.4e-5, which is the level of the sieve-stretch noise.
6. **The PAIR-versus-3+-point split is not canonical.** It depends on the modulus used for the Poisson baseline. Example: computing q = 3 in the lifted formulation Q = 6 (exact parity) makes PAIR alone miss HLc by 2.7e-4 instead of 2e-3. The asymptotic coefficients (c1, c2, d1, ...) are unique; the finite-L partial sums are not (section 3.3).

## 1. Exact reorganisation of LOS (2.11) by connected blocks

Write S_q(X) for the singular series of a finite set X and define the Ursell functions u(B) by S_q(X) = sum over partitions pi of X of prod_{B in pi} u(B), with u({x}) = 1. Then u({x,y}) = s(|x-y|), and u3 := u({x,y,z}) = S(xyz) - S(xy) - S(xz) - S(yz) + 2 equals S_{q,0}({x,y,z}). In general S_{q,0}(X) = sum over partitions of X **without singletons** of prod u(B) (MS's S_0 is the singleton-free part). Insert this into LOS (2.11):

D(a,b) = sum_{h = b-a (q)} e^{-h/H} Zt(h),  Zt(h) = sum_{A ⊂ {0,h}} sum_{T ⊂ U_h} (-kappa)^{|T|} sum_{pi of A∪T, no singletons} prod_{B in pi} u(B).

This is an identity: finite for each h, exactly LOS's expression, and exactly the model expectation when S is truncated at z (PAPER Prop. 2). The blocks in one partition are disjoint, so no variable is shared between two u's. That is what makes power counting possible: square-root cancellation happens inside each block, while products of blocks with shared points never occur.

**Block types and their size.** A block of size k contributes kappa^{#unmarked points} times a sum over its free points. Use the heuristic, verified below for k = 2, 3, that a connected k-point sum with one point fixed and smooth cutoff H grows like (log H)^{k-1}. Relative to D ~ H/q:
* floating block of size k (all points in T): kappa^k H (log H)^{k-1} -> (log H/H)^{k-1};
* block containing 0 (or h) and k-1 points of T: kappa^{k-1} (log H)^{k-1} -> the same order;
* block containing 0 and h and k-2 points of T: kappa^{k-2} (log H)^{k-1}/H -> the same order.

So the order is (number of points - number of blocks). First order: one 2-block. Second order: one connected 3-block (T3), or two 2-blocks (WICK). Third order: three 2-blocks, a 2-block with a 3-block, a connected 4-block, and so on.

Second-order truncation (SOE), per h, with P0 = sum_{t in U_h} s(t), Ph = sum_{t in U_h} s(h-t), Q = sum_{t1<t2 in U_h} s(t2-t1):
* PAIR: 1 + s(h) - kappa(P0 + Ph) + kappa^2 Q (this is X20's PAIRinf);
* WICK (exact disjoint two-block sums): kappa^2 s(h) Q + kappa^2 (P0 Ph - sum_t s(t)s(h-t)) - kappa^3 (P0 Q - sum_t s(t) r_t) - kappa^3 (Ph Q - sum_t s(h-t) r_t) + kappa^4 (Q^2 - sum_t r_t^2 + sum_{pairs} s^2)/2, with r_t = sum_{t' in U_h, t' != t} s(|t-t'|);
* T3: -kappa sum_{t in U_h} u3(0,t,h) + kappa^2 G_{-a}(h) + kappa^2 G_b(h) - kappa^3 F3(h), where G_c(n) = sum_{0<r1<r2<n, (c-r_i,q)=1} u3(0,r1,r2) (the 3-blocks anchored at 0, resp. reflected and anchored at h) and F3(h) = sum_{n<h adm} G_{a+n}(n) (floating triples).

src/soe.c evaluates all of these exactly in O(q h_max^2), with the exact S_q (Euler products over p <= 1e7 plus factor tables). Its PAIR column reproduces X20/X21's pair_zinf.json to 2e-8, and its z-truncated variant (src/soez.c) reproduces pair_z113.json to 1e-9.

## 2. Exact pair-level representation

Summing over h first turns each single-sum piece into smooth sums. With g(r) = e^{-r'/H}/(1 - e^{-q/H}) (r' in [1,q], r' = r mod q) and S_0(q,w;H) = sum_{t = w (q)} s(t) e^{-t/H} (LOS Prop. 2.1):
D_PAIR(a,b) = g(v) + S_0(q,v;H) - kappa sum_{w:(a+w,q)=1} g(v-w) S_0(q,w;H) - kappa sum_{w:(b-w,q)=1} g(v-w) S_0(q,w;H) + kappa^2 sum_{w1,w2} [(a+w1,q)=1][(a+w1+w2,q)=1] g(w1) g(v-w1-w2) S_0(q,w2;H),  v = b-a.
This is exact: LOS (2.17)-(2.19) are its leading terms. With S_0(q,w;H) = -(phi/2q)[w = 0] Lam + S_0^c(q,w) + R_w(H) and exact expansions of g, kappa = e^{gamma/H} - 1 and alpha^eps = e^{-gamma eps/H}, it gives PAIR's expansion to any order in 1/H, except that R_w(H) is only O(H^{-1+eps}): F_{q,chi}(s) has a natural boundary at Re s = -1. Numerically H R_w(H) does not converge for H in [250, 4000] (out/rho.json). The 1/H^2 term of PAIR, and hence d3, is therefore not a pure constant. Only an averaged or regularised value can be stated, and I give none.

## 3. Checks of the second-order truncation against the stored exact model values

### 3.1 SOE versus HLc113 (z = 113 sieve plus pair tail; X21's model files)
RMS over cells (src/cmp_soe.py, out/soe_q*.txt):

| q | L | E(LOS1fixed) | E(PAIRinf) | E(PAIR+WICK) | E(SOE) | (Lam/H)^3 |
|---|---|---|---|---|---|---|
| 3 | 29.94 | 7.98e-3 | 3.21e-3 | 1.82e-3 | 1.63e-3 | 1.5e-3 |
| 3 | 43.75 | 4.34e-3 | 1.91e-3 | 1.36e-3 | 7.17e-4 | 6.7e-4 |
| 4 | 29.94 | 7.66e-3 | 3.07e-3 | 3.58e-3 | 4.5e-6 | 1.6e-3 |
| 4 | 43.75 | 4.14e-3 | 1.66e-3 | 1.95e-3 | 5.8e-7 | 6.8e-4 |
| 5 | 29.94 | 1.33e-2 | 8.65e-3 | 8.75e-3 | 9.4e-4 | 1.5e-3 |
| 5 | 43.75 | 6.73e-3 | 4.61e-3 | 4.80e-3 | 4.3e-4 | 6.6e-4 |
| 7 | 29.94 | 1.47e-2 | 1.13e-2 | 1.03e-2 | 1.43e-3 | 1.5e-3 |
| 7 | 43.75 | 7.46e-3 | 5.39e-3 | 5.15e-3 | 5.7e-4 | 6.6e-4 |
| 8 | 29.94 | 9.79e-3 | 3.29e-3 | 3.71e-3 | 3.3e-4 | 1.6e-3 |
| 8 | 43.75 | 5.45e-3 | 1.81e-3 | 2.08e-3 | 1.5e-4 | 6.8e-4 |

* Between L = 29.94 and 43.75 the SOE residual falls by 2.2 to 2.5 times (q = 3, 5, 7, 8). (Lam/H)^3 falls by 2.3 times and (Lam/H)^2 by 1.7 times. The residual is third order, as power counting predicts. For q = 4 the third-order terms nearly vanish; I have no explanation.
* T3 alone is large: RMS 2e-3 to 1e-2, bigger than the whole PAIRinf error. WICK and T3 partly cancel.
* Practical consequence: no second-order asymptotic formula can reproduce HLc at 1e13 to 1e19 to better than about (LL/L)^3, i.e. 7e-4 for q = 3, against data errors of 5e-6. The all-orders model is needed in this range; the expansion explains it but cannot replace it.

### 3.2 Exponentiated (cluster-resummed) variants are worse
[(1+x)(1+y) + s(h)] e^z, with x = -kappa P0, y = -kappa Ph, z = kappa^2 Q (and its T3 analogue) has the right second-order content but a worse third-order content than SOE (src/cmp_res.py). The overlap exclusions matter at third order.

### 3.3 Dependence on the base modulus
The same truncation computed with the lifted modulus Q (q = 3 via Q = 6 or 12, 5 via 10, 7 via 14, 8 via 24, 4 via 12), aggregated back to classes mod q (src/cmp_lift.py), gives at L = 43.75:

| q | lift | E(PAIR_Q) | E(SOE_Q) | E(SOE_q) |
|---|---|---|---|---|
| 3 | 6 | 2.7e-4 | 1.7e-4 | 7.2e-4 |
| 5 | 10 | 1.6e-3 | 2.1e-4 | 4.3e-4 |
| 7 | 14 | 3.1e-3 | 2.8e-4 | 5.7e-4 |
| 8 | 24 | 1.3e-3 | 7.5e-5 | 1.5e-4 |
| 4 | 12 | 5.1e-4 | 1.3e-5 | 5.8e-7 |

The full sums (HLc) are identical in every formulation. The truncations are not: putting p = 2 (and 3) into the baseline instead of into the singular series is a much better starting point. Consequently "share of the pair-level part" (PAPER section 6) is a property of the chosen formulation, not of the primes. The canonical, formulation-free statement is the asymptotic one (sections 4 and 5).

## 4. The coefficient of (LL/L)^2

### 4.1 Pair level gives exactly zero
Leading logs only. x = -kappa P0 ~ Lam/(2H), since P0 = -(phi/2q) Lam + O(1) (the log comes from the class t = 0 mod q, which is admissible) and kappa phi/(2q) = gamma phi/(2qH) = 1/(2H). The same holds for y. z = kappa^2 Q ~ -(h/H) Lam/(2H), since Q = -(phi^2/2q^2) h Lam + O(h). Summing over h with e^{-h/H}:
* PAIR (linear): phi c D_main = 1 + 2x - x = 1 + x;
* PAIR + WICK (= [(1+x)(1+y) + s] e^z at second order): (1+x)^2/(1+x) = 1 + x.

Both are exactly linear in x: the x^2 (from xy), -2x^2 (from xz + yz) and +x^2 (from z^2/2, since sum e^{-h/H}(h/H)^2 = 2H/q) cancel. The s(h) piece gives -(phi/2)[a = b] Lam/H + O(Lam/H^2). So delta_PAIR+WICK = c1 Lam/H + 0·Lam^2/H^2 + O(Lam/H^2). Numerical check (q = 4, L = 50 to 250, src/large.py): free-fit Lam^2 coefficient +0.004 (PAIR) and +0.007 (PAIR+WICK), against 0.

### 4.2 Connected 3-point blocks
After summing over h, each T3 type is an anchored smooth 3-point sum:
* anchored at 0: kappa^2 (H/q) U_A(H), and its mirror kappa^2 (H/q) U_B(H) anchored at h;
* through 0 and h: -kappa U^{end}_v(H), with the outer point in class v;
* floating: -kappa^3 (H/q)(phi H/q) U(H).

Here U_{w1,w2}(H) = sum_{0<t1<t2, t_i = w_i (q)} u3(0,t1,t2) e^{-t2/H} = A_{w1w2} Lam^2 + B_{w1w2} Lam + C_{w1w2} + o(1).

**Leading coefficient** (out/u3_Q*.txt, src/fit_u3.py, fit on H in [15, 270]):

| Q | class | fitted A | (3/8) theta_Q^2 |
|---|---|---|---|
| 1 | all | 0.3764 | 0.375 |
| 2 | (0,0) | 0.0946 | 0.09375 |
| 4 | (0,0) | 0.0962 | 0.09375 |
| 3 | (0,0) | 0.1729 (registered test) | 0.16667 |
| 5 | (0,0) | 0.2399 (registered test) | 0.24 |
| 6 | (0,0) | 0.0433 (registered test) | 0.04167 |

Conjecture: A_{0,0} = (3/8) theta_q^2 = (3/2) lambda^2 with lambda = -phi/(2q) the pair log coefficient, and A_{w1w2} = 0 for every other admissible class pair.
* Heuristic for the class structure: log^2 needs two nested scale separations, t1 << t2 or t2 - t1 << t2. Each needs a pair log, which exists only for difference = 0 mod q, so both t1 and t2 must be 0 mod q.
* Numerically the off-class fits are clean for Q = 2, 4, 6 (|A| <= 0.02) but not for Q = 5: |A| up to 0.26 with fit residuals up to 2e-2. That is where the conjecture is weakest (registered secondary rule R-A4 failed, section 6).

**Assembly.** delta-contributions: γ^2 A Lam^2/H^2 from each anchored type (two of them); -phi γ^2 A [a = b] Lam^2/H^2 from the through-type (class v = 0 iff a = b); -γ^2 A Lam^2/H^2 from the floating type. With γ^2 A = (3/8)(gamma theta_q)^2 = 3/8:
delta_T3 = (3/8)(1 - phi[a = b]) Lam^2/H^2 + O(Lam/H^2), whose cell mean is 0 (so normalisation does not change it).

Hence **d1 = (3/8)(1 - phi[a = b]) = (3/4) c1**, the same in the variables (Lam, H) and (LL, L), since these differ only at order LL/L^2.

**Status.** Heuristic and conditional on (i) the uniform HL conjecture; (ii) the block power counting, supported by the third-order scaling of SOE - HLc (3.1); (iii) A_{0,0} = (3/8) theta^2, numerically identified (to 0.05 to 4 percent) and passed in a registered test, not proved; (iv) off-class log^2 vanishing, heuristic and numerically clean only for even Q.

Direct check at large L (src/t3fit.py): a free fit of the T3 part over L in [50, 280] gives Lam^2 coefficients -0.35 (q = 4, predicted -0.375) and -0.27 (q = 3). For q = 5, 7, 8 the free fits scatter by factors 2 to 3 around the prediction, because B and C are large there and the log range is short. So these fits neither confirm nor refute d1 for q >= 5.

### 4.3 Values
c1 diag = -(phi-1)/2, off-diag = +1/2. d1 = (3/4)c1: diag -(3/8)(phi-1), off-diag +3/8.

| q | phi | d1 diagonal | d1 off-diagonal |
|---|---|---|---|
| 3 | 2 | -0.375 | +0.375 |
| 4 | 2 | -0.375 | +0.375 |
| 5 | 4 | -1.125 | +0.375 |
| 7 | 6 | -1.875 | +0.375 |
| 8 | 4 | -1.125 | +0.375 |
| 10 | 4 | -1.125 | +0.375 |

q = 10 equals q = 5 under the relabelling of odd residues.

Sign: X20's ill-conditioned interpolation gave +0.35 for q = 3 (1,1). The derived value is -0.375. The interpolation also put large compensating values on LL/L^2 and 1/L^2, so it does not contradict this.

## 5. d2 and d3: composition, and why they were not obtained

Exact composition (H variables; the shift to (LL, L) adds c1 gamma/2 to d2 and (c2 - c1)gamma/2 to d3):
* PAIR: closed form in S_0^c(q,w) and elementary geometric constants via section 2, plus the non-convergent remainder R_w in d3;
* WICK: cross products Lam × (constants of P0, Ph, Q); the digamma constants from log(h/H) moments; in d3 additionally the min-kernel constant lambda^2 ∫∫(e^{-max(x,y)} - e^{-x-y}) dx dy/(xy) and mean squares of the oscillating parts of sharp partial sums of s (parity and small-modulus Ramanujan components; an Euler-type series that converges like sum 1/r^2);
* T3: B_{w1w2} (d2) and C_{w1w2} (d3) of the anchored sums, numerical only.

Numerical extraction from SOE at L = 50 to 280 with d1 fixed (src/d23.py, out/second_order_constants.json) is unstable. For q = 3 (1,1) d2 = -0.75 or +1.40 depending on the fit design, with d3 = +0.2 or -16. The pair (d2, d3) is constrained only along d3 ≈ -7.5 d2. I do not report values.

## 6. Registered prediction R-A (pure arithmetic)
REGISTRATION_x24.md and REGISTRATION_x24.sha256, frozen read-only at 03:02:59 UTC, before the Q = 3, 5, 6 runs.

| rule | result | verdict |
|---|---|---|
| R-A1: Q = 3 A_00 in [0.1600, 0.1733] | 0.17293 | PASS (near the upper edge, +3.8 percent) |
| R-A2: Q = 5 A_00 in [0.2304, 0.2496] | 0.23988 | PASS (-0.05 percent) |
| R-A3: Q = 6 A_00 in [0.03917, 0.04417] | 0.04331 | PASS (+3.9 percent) |
| R-A4 (secondary): off-class |A| < 0.35 A_00 | Q = 3: max 0.26 A_00, pass; Q = 5: up to 1.07 A_00 | FAIL |

The claim A_Q = (3/8) theta_Q^2 passes (R-A1 to R-A3). The secondary rule fails for Q = 5. Either the off-class log^2 coefficients are not zero (which would change d1 for q = 5 off the diagonal; the diagonal formula via the class (0,0) would stand), or, more likely given residuals up to 2e-2 and |D| up to 19, the fits are unstable at H <= 270 for Q = 5. A cheap later test: the same fit at N = 40000 (H <= 1000), which is O(N^2) arithmetic and needs no sieving.

## 7. Tail above z (item 2)

Exact statement. HLc's tail is Delta_z[ALL] = ALL(S_inf) - ALL(S_z). X20 approximates it by Delta_z[PAIR]. By section 1, Delta_z[ALL] = Delta_z[PAIR] + Delta_z[WICK] + Delta_z[T3] + O(third order × tail). The omitted part has two sources:

(a) **Products (WICK) and couplings (T3) of the tail with the small-prime structure.** Their size is the tail itself times a first-order factor: |Delta_z WICK + Delta_z T3| ~ |Delta_z PAIR| × O(Lam/H) × (class-dependent factor). Here |Delta_z PAIR| = 7e-5 to 2.4e-4 at z = 113 (X22). Measured: |HLc2 - HLc| = 9e-6 to 6e-5 at z = 113 (q = 3: 9e-6, q = 7: 5e-5).

(b) **Three or more coincidences mod p > z** (X22's 1/p failure of the product form). For m points congruent mod p the exact factor is 1 + (m-1)/p + O(1/p^2), against 1 + binom(m,2)/p for the product of pair factors. A triple t1 < t2 < t3 inside one gap with t2 = t1 and t3 = t1 (mod p) needs gap >= 2p. Counting such triples (about h^3/(6p^2) of them, weight c^3, gap density e^{-h/H}/H) gives
|E_3| <= sum_{p>z} (1/p) c^3 sum_{h>2p} e^{-h/H} h^3/(6 p^2) ~ sum_{p>z} (gamma^3/6)(1/p^3) e^{-2p/H} [ (2p/H)^3 + 3(2p/H)^2 + 6(2p/H) + 6 ] ~ (4/3) gamma^3 e^{-2z/H} / (H^2 log z) (leading for z ≳ H),
times O(1) class factors (and partly cancelling between cells, since rows sum to 1). Numbers (gamma = 1.5, H = 43):
* z = 113: 4.5 × 5.2e-3/8.7e3 ≈ 3e-6;
* z = 71: about 2e-5;
* z = 23: about 3e-4, a real part of the z = 23 residual.

The term falls below eps once z > (H/2) log((4/3) gamma^3/(eps H^2 log z)); for H ≈ 44 and eps = 1e-6 that means z ≳ 140. This estimate is heuristic: it bounds the term, not the full expansion. HLc2 includes (b) exactly, since u3 uses the exact local factors for p > z.

**Construction.** HLc2 = SIEVE(z) + SOE(S_inf) - SOE(S_z) (src/soez.c, src/tail2.py). z-drift (RMS over cells), at L = 29.9 / 43.7:

| q | HLc 23->113 | HLc2 23->113 | HLc 71->113 | HLc2 71->113 |
|---|---|---|---|---|
| 3 | 1.3e-4 / 1.4e-4 | 5.2e-5 / 2.3e-5 | 2.0e-5 / 1.3e-5 | 1.4e-5 / 7.6e-6 |
| 4 | 1.3e-4 / 1.2e-4 | 2.2e-5 / 1.1e-5 | 1.9e-5 / 1.1e-5 | 7.0e-6 / 3.7e-6 |
| 5 | 3.5e-4 / 2.4e-4 | 9.6e-5 / 4.6e-5 | 4.1e-5 / 2.3e-5 | 1.6e-5 / 7.8e-6 |
| 7 | 5.3e-4 / 3.5e-4 | 1.1e-4 / 5.0e-5 | 7.8e-5 / 4.2e-5 | 2.3e-5 / 1.3e-5 |
| 8 | 2.2e-4 / 1.8e-4 | 4.3e-5 / 2.2e-5 | 3.9e-5 / 2.8e-5 | 9.3e-6 / 5.4e-6 |

The remaining 71 -> 113 drift of HLc2 (4e-6 to 1.3e-5) is of the size of the stretch-sampling noise of the z = 71/113 sieve (two disjoint stretches agreed to 5e-7 to 1.2e-5 according to X21). With z = 113 the tail error is therefore no longer the limiting factor. It is third order in the tail (about Lam/H × 1e-5), plausibly 1e-6.

## 8. What is rigorous and what is not
* Rigorous (finite identities and verifiable computations): the block reorganisation (section 1); the exact pair representation (section 2); the q = 7 character bug and the corrected constants; the numerical values of the explicit sums; the model-level differences reported.
* Heuristic: everything that uses the uniform HL conjecture; the block power counting (supported numerically); d1 = (3/4)c1 (conditional as stated in 4.2); the R_3 constant 3/8 (numerically identified, registered test passed, not proved); the tail estimate in section 7(b).
* Not obtained: closed forms for d2 and d3; a proof that A_{w1w2} = 0 off the class (0,0).
