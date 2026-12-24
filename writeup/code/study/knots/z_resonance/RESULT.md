# Square-core resonance model for the near-field excess of V_A(r): refuted at the averaging step

Setup as va_measure.py (x_c = 27712.8, sigma = 0.1 Gaussian log-window, N = 1926 primes, P_0 = 476.6, odd squarefree k, chi_k = (k*/.)).

## 1. Exact decomposition (proved)
For each k and p, p' not dividing k: chi_k(pp') = chi_k(nn') with n = p - k, n' = p' - k (chi_k is a character mod k).
Write nn' = c s^2, c squarefree signed. Then chi_k(nn') = chi_k(c) (gcd(s, k) = 1 automatically when p, p' do not divide k).
Pairs with c = +1 (same signed core) contribute +1 each; c = -1 (same |core|, opposite sign) contribute sign(k*); the rest chi_k(c).
R(k) = [sum_pairs c=+1 w w' + sign(k*) sum_pairs c=-1 w w'] / P_k, computed with a squarefree-core sieve (resonance.py, resonance_D2.log, all k with r >= 0.255).

## 2. Resonance count vs measured V_A (computed)
| r bin | R (deterministic part) | V_A measured | V_A - USp |
|---|---|---|---|
| 0.33-0.42 | +0.149 | -0.018 | +0.13 |
| 0.42-0.55 | +0.188 | -0.005 | +0.12 |
| 0.55-0.71 | +0.283 | +0.063 | +0.16 |
| 0.71-0.91 | +0.733 | -0.032 | +0.05 |
| 0.91-1.17 (peak) | **+1.207** | **+0.191** | **+0.26** |
| 1.17-1.52 | +0.414 | -0.119 | -0.07 |
| 1.52-1.95 | +0.135 | -0.075 | -0.04 |
| 1.95-2.52 | +0.069 | -0.062 | -0.04 |
| 2.52-3.25 | +0.041 | +0.011 | +0.03 |
| 4.19-5.41 | +0.017 | +0.051 | +0.06 |
| 6.98-9 | +0.008 | +0.005 | +0.01 |

The -square term is negligible (|R_neg| <= 0.005): both signs of the shift rarely share a core. R has the right shape (peak at k = p, decay ~1/r) but is 4-6 times too large in the near field (1.21 vs 0.19 at the peak; relative to USp 1.21 vs 0.26) and has the wrong sign in the dip bins (R = +0.41, +0.14 where V_A - USp = -0.07, -0.04). It does not reproduce the 4.2-7 excess (0.017 vs 0.05).

## 3. The 'c != +-1 averages to zero' step is false (computed)
Exact over the full peak bin: rest = V_A - R = 0.191 - 1.207 = -1.02 (k-spread s.e. 0.03). The non-deterministic pairs carry a large negative mean that cancels 85 % of the resonance count. rest_split.py (40 k per bin, exact chi_k(p)chi_k(p') by core size): the cancellation is not confined to small |c|; the classes |c| in [10, 100) and [1e4, 1e5) are -0.41 and -0.86 in the peak bin (s.e. about 0.25 each at 40 k), small-|c| classes [2, 10) and [100, 1e4) are positive. No class is near zero. Reason: |nn'| is up to 0.1 k^2, so c ranges up to k^2 and E_k[chi_k(c)] over a bin of k is not small for most pairs (Polya-Vinogradov scale sqrt(c) exceeds the bin width); the pairs are not independent of k.

## 4. Registration
Clause of the directive not met (R does not reproduce D2 within 30 % in the peak bin): no fresh-cell prediction registered.

## Verdict
The square-core resonance picture explains the LOCATION of the peak (k = p, where shifts are small and many pairs share a squarefree core) but not its size or the dip: the deterministic same-core pairs are a 1.2 effect that is 85 % cancelled by the other pairs, so the +0.26 excess is a small residue of two large terms, consistent with 9mm's finding that it sits in cross-height correlations of the zeros. Elementary (no-zeros) derivation: refuted as proposed. Label: decomposition proved; model heuristic step refuted; counts computed.
