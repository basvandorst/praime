# Experiment H: predictions (written 2026-12-16 19:05 UTC, before any V(d) was measured)

Status at the time of writing: H1 is done (kappa_sr(n) for n = 14..27 measured through the S-array route,
files krs_*.txt and k6s_*.txt). No V(d), no N_r(d), no B(d) has been computed yet. The numbers below come
from predict.py and limit.py, which use only I(n) (Mobius formula) and Euler products; no prime data.
This file is never edited; corrections are appended below as dated paragraphs.

## Setup and notation

n = degree of the irreducibles, I = I(n), base = I^2/2^n, m = n - 2. Moduli d: squarefree products of
distinct monic irreducibles of degree >= 2 (d = 1 included). Phi(d) = prod (|P| - 1), w_d = prod 1/(|P| - 2).
N_r(d) = #{f irreducible, deg f = n, f = r mod d}. Since t(t+1) divides f - g for any two irreducibles of
degree n >= 2, and a nonzero multiple of t(t+1)d has degree >= deg d + 2,

    sum_h S(h) A(h) = S0 sum_{deg d <= n-3} w_d B(d),   B(d) = sum_r N_r(d)^2 - I,

and B(d) = 0 identically for deg d >= n-2 (only f = g survives). So the range deg d <= n-3 is exact, not
a truncation. V(d) := sum_r N_r(d)^2 - I^2/Phi(d) = B(d) + I - I^2/Phi(d).

## Derivation of the diagonal prediction

Over F2 the unit group (F2[t]/d)^* = prod F_{|P|}^* has odd order prod (2^deg P - 1), so every Dirichlet
character mod d is even (F2^* is trivial) and none is quadratic. Orthogonality gives

    sum_r N_r(d)^2 = (1/Phi(d)) sum_chi |pi(n; chi)|^2,   pi(n; chi) = sum_{f irr, deg n} chi(f),

with the principal character contributing I^2/Phi(d) exactly. Hence V(d) = (1/Phi(d)) sum_{chi != chi0} |pi(n;chi)|^2.

For chi != chi0 with conductor d* of degree D*, L(u, chi) = (1 - u) prod_{j=1}^{D*-2} (1 - alpha_j u)
times a factor prod_{P | d, P not | d*} (1 - chi*(P) u^deg P) with roots on |u| = 1; |alpha_j| = sqrt 2 (Weil).
The explicit formula for the von Mangoldt sum psi(n; chi) = -1 - sum_j alpha_j^n - (unit-circle roots), and
the irreducible count is

    n pi(n; chi) = psi(n; chi) - sum_{k | n, k >= 2} (n/k) pi(n/k; chi^k).

Normalisation: the count is of irreducibles, so the variance carries 1/n^2 relative to the von Mangoldt one.
The prime-power corrections are of size 2^(n/4) at most (k = 2, chi^2 is never principal because the group
has odd order; k = 3 with chi^3 = chi0 gives 2^(n/3) but only for the few characters of order 3), so they
enter |n pi|^2 at relative order 2^(-n/4) through a cross term of mean zero; the trivial zero and the
unit-circle roots enter at relative order 2^(-n/2) and 2^(-n). The diagonal approximation keeps
sum_j |alpha_j|^(2n) = (D* - 2) 2^n and drops sum_{j != k} (alpha_j conj alpha_k)^n.

Range: deg d <= n - 3, so the number of nontrivial zeros D* - 2 <= n - 5 < n. In the random-matrix model,
E|Tr U^n|^2 = min(n, N) = N for N = D* - 2 < n, so in the whole range that matters the diagonal and the
Keating-Rudnick (q -> infinity) answer coincide: the off-diagonal sum has mean zero in the matrix model.
What is unknown at q = 2 is whether the off-diagonal sum cancels when averaged over the characters.

Summing D* - 2 over the characters of d: with d = prod P_i, deg d* = sum_i deg P_i [chi_i != 1], so
sum_chi deg d* = Phi(d) sum_{P|d} deg P (|P| - 2)/(|P| - 1). Therefore

    **V_diag(d) = (2^n / n^2) g(d),   g(d) = sum_{P | d} deg P (|P| - 2)/(|P| - 1) - 2 + 2/Phi(d).**

Special cases: g(1) = 0; g(t^2+t+1) = 0 (L(u,chi) = 1 - u, no nontrivial zeros); for a prime P of degree k,
g = (k - 2)(|P| - 2)/(|P| - 1); for a cubic prime g = 6/7 and the single zero makes the diagonal exact up to
the corrections above.

## The resulting prediction for kappa_sr

kappa_sr(n) = 2^n [X/Y - 1], X = S0 sum_{deg d <= m-1} w_d [1/Phi(d) - 1/I + V(d)/I^2], Y = sum_h S^2 / 2^n,
with Y exact from the divisor DP (sum_h S^2 = S0^2 sum_{k<m} x_k (2^(m-k) - 1)). Substituting V = V_diag
gives kappa_sr^diag(n), computed exactly in rationals (predict.py). Generating functions:
W(z) = prod (1 + z^deg P/(|P|-2)), W_Phi(z) = prod (1 + z^deg P/((|P|-1)(|P|-2))),
G(z) = W(z) L(z) - 2 W(z) + 2 W_Phi(z), L(z) = sum_P deg P (|P|-2)/(|P|-1) * w_P z^deg P/(1 + w_P z^deg P).
Then sum_d w_d V_diag(d) = (2^n/n^2) sum_{k <= n-3} [z^k] G.

As n -> infinity (I = 2^n/n (1 - eps_n), eps_n -> 0), with S0 sum_{k <= m-1} [z^k]W = m + 2 + o(1) and the
section 12/13 expansion S0^2 R2(m) = m^2/2 + (9/2 + 2 Sigma) m + C, the m^2 and m terms cancel identically
(S0 sum_{k<=m-1} [z^k]G = m^2/2 - (1/2 + 2 Sigma) m + gamma) and

    kappa_sr^diag(inf) = [gamma - 4 + C - T] / M = **1.9528580748065684**,
    gamma = 4.98719800241..., C = 16.648252642475075, T = 8 prod_{deg P >= 2} (1 + 1/(|P|-1)^2) = 9.4781305799746115.

(limit.py: 1.95285807480656835063 at m = 100, 120, 140 to 20 digits.) This is below the ronde4 working value
kappa_sr = 2.

| n | I | base | predicted sum_d w_d V_diag(d) | / base | kappa_sr^diag(n) |
|---|---|---|---|---|---|
| 14 | 1161 | 82.27 | 1.04140e3 | 12.658 | 1.73959 |
| 15 | 2182 | 145.30 | 2.23038e3 | 15.350 | 1.91423 |
| 16 | 4080 | 254.00 | 4.73135e3 | 18.627 | 1.83571 |
| 17 | 7710 | 453.52 | 9.95342e3 | 21.947 | 1.95246 |
| 18 | 14532 | 805.58 | 2.08025e4 | 25.823 | 1.87400 |
| 19 | 27594 | 1452.31 | 4.32438e4 | 29.776 | 1.95224 |
| 20 | 52377 | 2616.26 | 8.94974e4 | 34.208 | 1.91271 |
| 21 | 99858 | 4754.84 | 1.84539e5 | 38.811 | 1.95001 |
| 22 | 190557 | 8657.45 | 3.79315e5 | 43.814 | 1.93045 |
| 23 | 364722 | 15857.47 | 7.77594e5 | 49.036 | 1.95292 |
| 24 | 698870 | 29112.06 | 1.59040e6 | 54.630 | 1.93965 |
| 25 | 1342176 | 53686.99 | 3.24634e6 | 60.468 | 1.95285 |
| 26 | 2580795 | 99249.23 | 6.61495e6 | 66.650 | 1.94607 |
| 27 | 4971008 | 184110.71 | 1.34585e7 | 73.100 | 1.95267 |

The even-n values sit lower because of eps_n = 2^(-n/2) (the I deficit), multiplied by an O(n^2) sum.

Sensitivity, stated now so it cannot be tuned later: kappa_sr - kappa_sr^diag = (S0/M)(agg_diag/base) * rho,
rho = sum w_d (V - V_diag) / sum w_d V_diag, i.e. 58 rho at n = 27. A 10 percent aggregate tolerance
therefore allows kappa_sr to be off by 5.8. The H4 rule as registered in PREREG is a weak test of kappa_sr.

## H2: which moduli

The weights do not decay: S0 sum_{deg d = k} w_d -> 1 (table in predict.py output: 0.99998..1.00005 for
k >= 13) and [z^k]G grows like 0.3 k, so the weighted sum is dominated by the largest degrees and no cutoff
in deg d is admissible. H2 therefore measures B(d) and V(d) for every modulus with deg d <= n - 3
(about 0.22 * 2^(n-2) moduli; 7.4 million at n = 27), via B(d) = sum of the twin counts over the nonzero
multiples of t(t+1)d, and independently by direct residue counting for all moduli at n <= 20 and for a
random sample at n = 27. Measured for n = 14..27 (n = 27 is the memory limit: 2^25 doubles in the transform).

## Pass rules

* **H3 (identity, binding):** S0 sum_{deg d <= n-3} w_d [sum_r N_r^2 - I] equals the S-array engine's
  sum_h S A with relative difference <= 1e-10 at every n measured. Additionally (supplementary) the direct
  residue counts must equal B(d) from the twin counts exactly, modulus by modulus, wherever both exist.
* **H4 (diagonal, binding):** rho_agg(n) = sum_d w_d V(d) / sum_d w_d V_diag(d) satisfies |rho_agg - 1| <= 0.10
  at n = 27 (the largest n).

## Supplementary predictions (registered now, not part of the PREREG pass rules)

* S1. Cubic prime moduli (t^3+t+1, t^3+t^2+1): one nontrivial zero, so V/V_diag = 1 up to the prime-power
  and trivial-zero corrections: |V/V_diag - 1| <= 2^(2 - n/2 + n/(2p)), p the smallest prime factor of n
  (0.044 at n = 26, 0.0078 at n = 27, 1.3e-3 at n = 25).
* S2. d = t^2+t+1: V_diag = 0; |V| < 1 when 3 does not divide n; for 3 | n, V = (2/(3n^2)) (n/3)^2 I(n/3)^2
  to leading order (from chi^3 = chi0), e.g. about 240 at n = 27, against base = 1.8e5.
* S3. Per degree k of d, rho_k = sum_{deg d = k} w_d V / sum_{deg d = k} w_d V_diag approaches 1 as the
  number of moduli of degree k grows; I expect |rho_k - 1| < 0.1 for every k >= 8 at n = 27. No pass rule.
* S4. The kappa_sr comparison is NOT blind: kappa_sr(n) was measured in H1 before this file was written
  (values 1.69 to 2.21). The predicted limit 1.95286 and the table above are parameter-free; the comparison
  is reported, not scored.

## Correction (2026-12-16 19:05 UTC, still before any V(d) measurement)

S1: the example value for n = 25 is wrong arithmetic. The bound 2^(2 - n/2 + n/(2p)) with p = 5 gives
2^(-8) = 0.0039 at n = 25, not 1.3e-3. The rule itself is unchanged.
