# Prior-art gate: KNOTS 10a, 10b, 10c, 9yy (24 Dec 2026, ~21:30 UTC)

Scope: the shift law for the Legendre column at k ~ p (and k ~ b p), the Hardy–Littlewood (HL) count of primes k ± m² as the peak, the HL cross terms between squarefree cores, and the Harper-regime fourth cumulant. Twelve web searches (arXiv, Cambridge, Annals, NSF PAR); no computation.

## Table

| # | Our statement | Literature found | Label | Justification |
|---|---|---|---|---|
| 1a | Identity (p/k) = ((p-k)/k); column at k ~ p = character (·/k) at the shifts p - k | Trivial periodicity; not found used as a mechanism anywhere | classical identity, **new use** | No source frames the family variance over k of Σ_p (p/k) through square shifts |
| 1b | Count of primes k ± m² in a window, mean from PNT, HL singular series S(k) | Hardy–Littlewood Conjecture F (1923); Baier–Zhao prove Σ_{n≤x} Λ(n²+k) ~ S(k) x on average over k (Math. Ann. 2007; dispersion version 2008/09); Friedlander–Granville-type irregularities for quadratic families surveyed by Baier–Zhao | **classical / known on average** | The count itself is textbook; the on-average asymptotic over k is exactly Baier–Zhao's theorem |
| 1c | Variance over k of N₁(k): HL variance over k comes only from q ≡ 1 mod 4 (q ≡ 3 mod 4 cancels between k + m² and k − m²); factor 1.0790 | Baier–Zhao give a mean-square ERROR bound over squarefree k (second moment of the deviation), not the second moment of S(k) itself; Gallagher/Kuperberg/Kowalski compute moments of singular series for k-tuples and prime pairs, not for n² + k | **new** (modest) | The explicit second moment of S(−4k) over k ≡ 1 mod 4 with the ± cancellation rule was not found |
| 1d | Peak of the column variance = E[N₁² − N₁]/P, 70 % of V₁ − V₃; no square shifts for k ≡ 3 mod 4 (parity split) | Nothing | **new** | The reading of the Legendre-column variance at k ~ p as an HL count is not in print; the mod-4 obstruction is elementary but unreported in this role |
| 2 | Same at k ~ b p, odd b, k ≡ b mod 4 (b = 3, 5, 7), via (p/k) = (n/p), n = k − bp | Nothing | **new** | No source on resonances of Σ_p (p/k) at rational k/p |
| 3a | HL local cross terms between cores c, c' with selection and sign rules; own_c ∝ 1/c | Singular-series correlations between different shifts are the Gallagher–Montgomery–Soundararajan technology (moments of singular series); the specific factorised E_q with the symbol (cc'/k) coupling is not found | **new combination** | Known tools (local densities, family average of (k/q)) in a new pairing |
| 3b | Core series does not converge; remainder = smooth–rough cross = dual (Fourier) side | Pólya–Vinogradov expansion and Montgomery–Vaughan "Mean values of character sums" (Canad. J. Math. 1979) are the classical dual side; Heath-Brown's large sieve for real characters (Acta Arith. 1995, from memory, not fetched) bounds Σ_k \|Σ_p a_p (p/k)\|² ≪ (K + N) Σ\|a_p\|² and is NOT tight at K ~ N, which is exactly our regime | classical bound, **new observation** | That the off-diagonal excess at k ~ p is where the quadratic large sieve loses is implicit in Heath-Brown but the HL-count explanation is ours |
| 4a | Fourth cumulant zero at the pair scale and far field, Gaussian closure | Harper (J. Inst. Math. Jussieu 2025): CLT for quadratic character sums over short intervals as q varies over primes; Lamzouri "Legendre paths" (variance H, Gaussian) | **known (analogue)** | Our pooled-primes Gaussianity away from resonance matches the random-model CLTs; our object (sum over PRIMES, modulus averaged) differs |
| 4b | At k ~ p, class p ≡ 1 mod 8, the column is a random multiplicative function (k/·) at shifted primes (p − k)/8; heavy tail from smooth shifts; R₄ = +0.5 P² | Soundararajan–Xu (arXiv 2212.06098, Cor. 1.4): CLT for Steinhaus RMF over shifted primes p + k, fixed k, via multiplicative energy / fourth moment; Shala (arXiv 2602.20086) controls the fourth moment by restricting to few large prime factors (Rademacher and Steinhaus); Munsch–Shparlinski–Sun–Xiao (arXiv 2604.23661) "Square products, moments of quadratic character sums and RMF over short intervals", moments over primes p ∈ [Q, 2Q] | **new combination** | The RMF-at-shifted-primes model is in print (Soundararajan–Xu) for FIXED shift k and varying prime; ours varies the modulus k with the primes fixed in a window, and the 2-adic class selection (p ≡ 1 mod 8) and the value 0.5 are not found |
| 5 | Mechanism for bias in Legendre matrices via square shifts | Only Legendre-matrix determinant/eigenvalue papers (Sun, Wu, et al. 2020–2024) and Chebyshev-bias papers (Rubinstein–Sarnak; Hutama 2016) | **new** | No statistical study of the (p/q) prime-pair matrix found |

## Verdict

- Classical input: HL Conjecture F and its on-average proof (Baier–Zhao); Pólya/Montgomery–Vaughan dual expansion; quadratic large sieve.
- New (not found in print): the identification of the column-variance near field of the Legendre matrix with HL counts of k ± m² (10a), the b-ladder with k ≡ b mod 4 (10b), the factorised core cross terms (10c), the localisation of the fourth cumulant to k ~ p, p ≡ 1 mod 8 (9yy), and the RMF-at-shifted-primes reading with the modulus as the random variable.
- Caution for the write-up: cite Soundararajan–Xu for "random multiplicative function at shifted primes" (they have the CLT for fixed shift), and Harper 2025 / Munsch et al. 2026 for Gaussianity of quadratic character sums over short intervals; say our object differs (primes fixed, modulus averaged, resonance at k ~ p).

## Top references

1. S. Baier, L. Zhao, Primes in quadratic progressions on average, Math. Ann. 338 (2007). https://arxiv.org/abs/math/0605563
2. S. Baier, L. Zhao, On primes represented by quadratic polynomials (dispersion method, wider range). https://arxiv.org/abs/math/0701577
3. K. Soundararajan, M. W. Xu, Central limit theorems for random multiplicative functions (Cor. 1.4: shifted primes). https://arxiv.org/abs/2212.06098
4. A. J. Harper, A note on character sums over short moving intervals, J. Inst. Math. Jussieu (2025). https://arxiv.org/pdf/2203.09448
5. M. Munsch, I. Shparlinski, Y. Sun, ? Xiao, Square products, moments of quadratic character sums and random multiplicative functions over short intervals (2026). https://arxiv.org/pdf/2604.23661
6. H. L. Montgomery, R. C. Vaughan, Mean values of character sums, Canad. J. Math. 31 (1979). https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9372DCDEE648FF605F66A10314977F5F/S0008414X00012116a.pdf/mean-values-of-character-sums.pdf
7. J. Friedlander, A. Granville, Limitations to the equi-distribution of primes I, Annals 129 (1989). https://annals.math.princeton.edu/1989/129-2/p04
8. (from memory, not fetched) D. R. Heath-Brown, A mean value estimate for real character sums, Acta Arith. 72 (1995).

Searches not fetched in full text: 2604.23661 (only a fragment), 2212.06098 (abstract and corollary statement only).
