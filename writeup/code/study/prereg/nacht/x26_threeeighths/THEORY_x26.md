# X26: the three-point constant 3/8 (9/4): normalisation, literature, derivation

Agent X26, 2026-12-18, 03:20 to 03:55 UTC. Heuristic unless called rigorous or a theorem.

## 1. What exactly the claim is (normalisation)

* S = Hardy-Littlewood singular series; S_Q = the same without the primes dividing Q.
* MS's S_0 of a set D is sum over J ⊆ D of (-1)^{|D \ J|} S(J), with S(∅) = S({d}) = 1. For three points:
  u3(0,t1,t2) = S_0({0,t1,t2}) = S(0,t1,t2) - S(0,t1) - S(0,t2) - S(t1,t2) + 2.
  This is exactly what x24 src/u3sum.c sums (u3 = S3 - S2[x] - S2[y] - S2[y-x] + 2). So the subtracted terms are the three pair series and the constant 2, i.e. X24's u3 IS the Montgomery-Soundararajan S_0 of the 3-set (and the Ursell/connected 3-point function).
* Anchored smooth sum (X24): U(H) = sum_{0<t1<t2} u3(0,t1,t2) e^{-t2/H} = A log^2 H + O(log H).
* Unordered triples: sum_{1<=d1<d2<d3<=h} S_0({d1,d2,d3}) = sum_{m<h} V(m), V(m) = sum_{0<t1<t2<=m} u3(0,t1,t2) (translate d1 to 0). If V(m) = A log^2 m + O(log m), the unordered sum is A h log^2 h (1 + O(1/log h)). The leading coefficient is the same for the smooth and the sharp cutoff (they differ by an O(1) shift of log H).
* Ordered distinct triples (R_3(h) of Montgomery-Soundararajan, Kuperberg, de la Breteche): 6 times the unordered sum.

So: A = 3/8 (anchored or unordered) is the same statement as **R_3(h) ~ (9/4) h log^2 h** (ordered, MS convention). X24's "R_3(h) ~ (3/8) h log^2 h" is correct only in the unordered convention.

## 2. Literature verdict: KNOWN (Q = 1), and proven

Read at full-text level (text extracted from the arXiv PDFs; files in dl_kup/, dl_dlb/):

* **R. de la Breteche, "Repartition conjointe de trois nombres premiers et applications", arXiv 2410.02480 (v1 3 Oct 2024, v2 3 Nov 2026).** With R_k(h) := sum over distinct d_1..d_k in [1,h] of S_0({d_1..d_k}) (MS's definition, ordered tuples), his Theoreme 1.1 reads:
  "Lorsque h > 3, nous avons R_3(h) = (9/4) h (log h)^2 (1 + O((log_2 h)^12 / log h))."
  This is unconditional (R_3 is an explicit arithmetic sum). He adds: "La valeur 9/4 correspond a celle conjecturee par Kuperberg [9][section 5] apres des calculs numeriques." His Theoreme 1.3 (conditional on a uniform 3-tuple HL with error E_3) gives the third moment
  M_3(X,h) = (h/X) ∫_0^X ( -(9/4)(log h)^2 - 3(log h - B) log x + (log x)^2 ) dx + O(...), B = 1 - gamma - log 2 pi.
  On residue classes: "Recemment, Leung [12] a etudie des generalisations de R_k(h) ou les conditions d_j ≡ a mod r sont rajoutees ... Il est clair que nos methodes fonctionnent dans ce cadre." No class-restricted constant is stated.
* **V. Kuperberg, "Odd moments in the distribution of primes", Algebra & Number Theory 19 (2025) 617-666, arXiv 2109.03767.** Theorem 1.2: R_3(h) << h (log h)^5. Conjecture 1.1: R_k(h) ≍ h^{(k-1)/2} (log h)^{(k+1)/2} for odd k. "For k odd, we do not know, even heuristically, which terms contribute to the main term in R_k(h); for this reason, we do not know what the constant should be in front of the asymptotic." Section 5: she computes (1/6) R_3(h) = sum_{1<=d1<d2<d3<=h} S_0 for h <= 20000 and finds "an experimental best fit value of A = 0.373727" for A h (log h)^2. Section 6, Questions 6.5 and 6.6, ask for exactly the smooth-weight and arithmetic-progression versions (sum of S_0 times Phi_1(h_1/H)...Phi_k(h_k/H), with h_i ≡ a_i mod q_i).
* Montgomery-Soundararajan [MS04]: their result R_k(h) = mu_k(-h log h + Ah)^{k/2} + O(h^{k/2 - 1/(7k) + eps}) (mu_k = 0 for odd k) is quoted here from de la Breteche's (1.1); I did not open MS04 itself.

Abstract level only: S.-K. Leung, arXiv 2402.07941 (moments of primes in progressions to a large modulus; abstract does not show a k = 3 constant). B. Ugurdogan, arXiv 2611.37224 (27 Nov 2026): sum_{1<=a<h} S({0,a,h}) = S({0,h})(h - log h) + O((log h)^{8/9+eps}) along h = 3·2^k (a fixed-endpoint sum; it is X24's "through" T3 type, which only carries one log). Not checked for lack of time: Bloom-Kuperberg arXiv 2312.09021 (upper bounds for odd k, per its abstract), Gallagher, Bogomolny-Keating, de la Breteche-Fiorilli.

**Verdict.**
* Q = 1 (R_3(h) ~ (9/4) h log^2 h, unordered 3/8): **known** — numerically by Kuperberg (A = 0.3737 for the unordered sum, 2021/2025), proved by de la Breteche (Theoreme 1.1, with explicit relative error (log_2 h)^12/log h). X24's "new constant" and PAPER_consec_v2 section 1.3 item 5 / section 6.3 must cite these and drop any priority claim for the constant. (X21's screening listed 2410.02480 at abstract level only; the abstract does not show the constant.)
* Class (0,0) mod Q with S_Q, coefficient (3/8) theta_Q^2, and the vanishing of the other classes: **not found stated** anywhere I read; de la Breteche says his method covers residue-class conditions but gives no constant. So this part is at most "partly known" (method available, statement not in print as far as checked).
* The use of the constant (d1 = (3/4) c1 for the consecutive-prime bias) is not in any of these sources.

## 3. Derivation of 9/4 (heuristic, every constant computed)

### 3.1 Frequency expansion
MS's expansion (de la Breteche eq. before (1.1)): S_0(D) = sum over r_1..r_k ∈ Q/Z, all r_i ≠ 0, sum r_i = 0, of prod f(r_i) e(sum r_i d_i), with f(a/q) = mu(q)/phi(q) for (a,q) = 1.

For three points {0,t1,t2} the phase is e(r2 t1 + r3 t2), r1 = -r2 - r3.

### 3.2 Box sum and the "incoherence rule"
Take the box sum T(H) = sum over (t1,t2) ∈ [-H,H]^2, t1, t2 ≠ 0, t1 ≠ t2, of u3(0,t1,t2). By translation and reflection invariance of S_0 and since the leading log^2 does not depend on the precise cutoff, T(H) = 6 A log^2 H + O(log H) (two orderings of (t1,t2) times three positions of 0 among the three points). Inclusion-exclusion over the excluded set {t1 = 0} ∪ {t2 = 0} ∪ {t1 = t2}:
sum over Z^2 minus the three lines plus 2 × (origin).
The phase restricted to the line t1 = 0 is e(r3 t2), to t2 = 0 is e(r2 t1), to t1 = t2 is e(-r1 t). The rule used by MS for k = 2: a sum over a window of length H of e(rt), averaged over the numerators with the arithmetic weights, is ≈ 0 if the denominator q of r is << H (complete cancellation), and ≈ its t = 0 term, 1, if q >> H (no coherence). Write eps_i = [q_i >> H]. Then the plane sum is ≈ eps_1 eps_2 eps_3 (if any r_i has a small denominator, the sum along the corresponding direction cancels), each line gives eps_i, the origin 1:

Phi = eps1 eps2 eps3 - eps1 - eps2 - eps3 + 2 = max(#small - 1, 0)   (values 2, 1, 0, 0 for 3, 2, 1, 0 small denominators).

Check on k = 2 (pair): Phi_2 = eps - 1 over r ≠ 0 with weight f(r)f(-r), so sum_{0<|t|<=H} (S(t) - 1) ≈ -sum_{q<=H} mu^2(q)/phi(q) = -log H, i.e. -(1/2) log H one-sided: MS's pair result.

### 3.3 The weight measure
Z(s1,s2,s3) = sum over admissible (r1,r2,r3) of prod f(r_i) q_i^{-s_i}. By CRT the condition sum r_i ∈ Z holds prime by prime, so p divides exactly two of the q_i or all three (never exactly one). Local weights: p in two of them: (p-1) solutions of a_i + a_j ≡ 0, weight (p-1)(1/(p-1))^2 = 1/(p-1); p in all three: (p-1)(p-2) solutions of a1+a2+a3 ≡ 0 with all a_i ≠ 0, weight -(p-2)/(p-1)^2. Hence

Z(s) = prod_p [1 + (p^{-s1-s2} + p^{-s1-s3} + p^{-s2-s3})/(p-1) - (p-2) p^{-s1-s2-s3}/(p-1)^2]
     = zeta(1+s1+s2) zeta(1+s1+s3) zeta(1+s2+s3) / zeta(1+s1+s2+s3) × G(s),

and G(0) = 1 exactly: at s = 0 the local factor is 1 + 3/(p-1) - (p-2)/(p-1)^2 = p^2/(p-1)^2, and (1-1/p)^3 (1-1/p)^{-1} p^2/(p-1)^2 = 1 for every p (p = 2 included). Near s = 0, Z ≈ (s1+s2+s3)/((s1+s2)(s1+s3)(s2+s3)).

In the variables u_i = log q_i (in units of log H): 1/((s1+s2)(s1+s3)(s2+s3)) is the Laplace transform of the push-forward of Lebesgue measure dv12 dv13 dv23 on R_+^3 under u1 = v12 + v13, u2 = v12 + v23, u3 = v13 + v23 (v_ij = log of the primes shared by q_i and q_j only). The factor s1+s2+s3 (the primes common to all three, 1/zeta(1+s) ≈ s) acts as -(d1 + d2 + d3) on the test function. So

T(H)/log^2 H → ∫ Phi dN = -∫_{R_+^3} (d1+d2+d3) Phi(u(v)) dv = sum_i ∫ delta(u_i - 1)(1 - eps_j eps_k) dv.

### 3.4 The integral
By symmetry, 3 × ∫ delta(u1 - 1)(1 - [u2 > 1][u3 > 1]) dv. On u1 = 1 put v12 = a, v13 = 1 - a (a ∈ [0,1], unit Jacobian), v23 = b ≥ 0. Then u2 = a + b and u3 = 1 - a + b, and both exceed 1 iff b > max(a, 1-a). So the inner integral is ∫_0^∞ [b < max(a,1-a)] db = max(a, 1-a), and

6A = 3 ∫_0^1 max(a, 1-a) da = 3 × 3/4 = 9/4,  A = 3/8.

So R_3(h) ~ (9/4) h log^2 h (ordered) and the anchored/unordered constant is 3/8, in agreement with de la Breteche's theorem and Kuperberg's fit 0.3737. Same level of rigour as the standard MS diagonal heuristic for k = 2: the transition "q << H versus q >> H" is treated as sharp (it only moves logs by O(1), which affects the log term, not log^2), and the cancellation inside each line sum after averaging over numerators is assumed. The three zeta factors alone would give log^3 (MS's cancellation for odd k); the 1/zeta from primes dividing all three denominators turns it into a derivative and leaves log^2. This also answers Kuperberg's remark that the main-term mechanism was not known heuristically: in this picture it is a boundary effect of the frequency cone at the three coincidence lines.

### 3.5 Residue classes (S_Q, t1 ≡ w1, t2 ≡ w2 mod Q)
* Frequencies now have denominators coprime to Q, so G_Q(0) = prod_{p|Q} (1 - 1/p)^2 = theta_Q^2 (the omitted local factors of zeta^3/zeta at p | Q).
* Restricting t to a class mod Q does not change "small q cancels" (q coprime to Q), but the incoherent (large q) part of a line or plane sum is its origin term, which lies in the class only if the class contains 0. Every term of Phi is therefore multiplied by [w1 = 0][w2 = 0].
* Result: A_{0,0} = (3/8) theta_Q^2 (6A = (9/4) theta_Q^2) and **A_{w1,w2} = 0 for every other class pair**, also for odd Q. This reproduces X24's (0,0) constant and his conjectured class structure, and it is the prediction registered in REGISTRATION_x26.md (frozen 03:29:54 UTC; this derivation was done before the registration and written up after it).
* Consequently X24's d1 = (3/4) c1 is unchanged for q = 5 off the diagonal (to the extent the rest of his d1 heuristic holds).

### 3.6 Why the obvious real-space heuristic fails (for the record)
For fixed t1 one can show (same rule) that the mean of u3(0,t1,t2) over t2 >> t1 is -s(t1)/t2 (exact check: t1 = 1 gives u3 = 2 - S(t2) - S(t2 - 1), whose sum is log Y). Assuming this uniformly up to t1 ~ t2 and using mean s(t1) = -1/(2 t1) gives A = 1/4 + 1/4 = 1/2, not 3/8. The data (Kuperberg's 0.3737, X24's 0.376, X26's runs) rule out 1/2. The law is not uniform: for t1 = t2^theta the effective coefficient is reduced, in the frequency picture the factor max(a,1-a) (average 3/4) takes the place of 1; I did not work out the exact real-space translation of this factor. So the 3/8 cannot be obtained by multiplying pair-level mean densities; the triple-coincidence primes (the 1/zeta factor) are essential.
