# Loop of 20 December 2026: the origin deficit without the model

Question (EXPERIMENTS.md, open question 1): the four-point energy of the primes in the window [1, x] is 1.0–1.4 % of D below the Hardy–Littlewood prediction, and only there (blocks 4–7). Is there a signature of this that needs no higher-order model?

Pipeline (own code, `origin2.py`): f = Λ on [y+1, y+x]; R(h) = Σ f(n)f(n+h) by FFT; main term conditioned on the residues mod W = 2310,
main_W(h) = Σ_a N_a N_{a+h} (W/x)(1 − h/x) S_{>11}(h), N_a = Σ_{n≡a} f(n); E_W = R − main_W; D(h) = Σ f(n)²f(n+h)²; h ≤ H = x/2.
e = Σ_h E_W²/Σ_h D. No three- or four-point terms are subtracted. Machine: 2 cores, each window at 2^20 takes a few seconds.

## 1. Raw residual energy: the origin is on the trend (origin2.py, origin3.py, data origin3_rows.tsv)

e of the window [kx, (k+1)x] divided by the mean of 12 far windows (k random in [300, 3000]):

| x | k = 0 | 1 | 2 | 3 | 4 | 8 | 16 | 64 |
|---|---|---|---|---|---|---|---|---|
| 2^14 | 0.260 | 0.430 | 0.512 | 0.567 | 0.566 | 0.630 | 0.789 | 0.813 |
| 2^16 | 0.299 | 0.455 | 0.589 | 0.561 | 0.636 | 0.666 | 0.690 | 0.800 |
| 2^18 | 0.364 | 0.514 | 0.585 | 0.613 | 0.621 | 0.711 | 0.769 | 0.862 |

This factor-3 movement is the ln-weight scaling of the off-diagonal terms (W1/D ∝ 1/ln²; the review in BLOK4_5_6 saw the same: 0.197 at the origin, 0.455 far). Against the regressor u = Hx/D the shifted windows (22 values of k from 1 to 2048, five octaves) follow a smooth curve; extrapolating it to the origin gives a residual between −2.5 and +5.6 % of D depending on the fit form (linear or quadratic in u), with per-window scatter 1.3–2.4 %. Conclusion: without the exact higher-order model the origin cannot be resolved below about 3 % of D. The 1.2 % deficit is not visible this way.

## 2. Count rigidity per class has no step at k = 2 (rigid1.py)

R(k) = mean over the 480 coprime classes a mod 2310 of (N_a − x/φ(W))² divided by the independent-weight model variance Σ_{n≡a}[(W/φ)ln n − (W/φ)²]; mean over x = 2^14..2^20:

| k | 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 256 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|
| R | 0.115 | 0.118 | 0.124 | 0.128 | 0.135 | 0.140 | 0.141 | 0.153 | 0.160 | 0.176 |

(se 0.01 each.) The primes' class counts are 6–9 times more rigid than the independent model everywhere; the profile is a slow ln k, not the deficit's step between k = 1 and k = 2. A derivation also shows class counts enter E_W only at order ln y per h, so count rigidity is not the mechanism.

## 3. Smoothness across octaves (nest1.py, nullnest.py)

rms deviation of e from a quadratic in j over the nested windows [y0+1, y0+2^j], j = 14..20, in % of mean e:
origin 1.26; y0 = 2^20: 1.24; 2^22: 2.67; 2^24: 2.49; 2^26: 3.34; 2^28: 1.28; 10^9: 3.12; 4·10^9: 2.98.
Random sieve (random class per odd prime ≤ 1024, constant weight, same pipeline, 40 realisations): median 3.42, 10th percentile 2.00, minimum 0.69; adjacent nested octaves correlate only 0.0–0.4.
The origin is at about the 3rd percentile of the null, but so is the family anchored at 2^20 and at 2^28: nested prime windows are somewhat smoother than the null everywhere. No origin-specific rigidity in this statistic.

## 4. The fingerprint: residual variance by class of h (hclass.py, hclass2.py, hclass3.py)

Within one window the ratio r_p = v(p | h)/v(p ∤ h), v = Σ_{h in class, even} (E_W − mean)²/Σ D, shares the window's weight structure, so the ln confound cancels at first order.

r3 along the shift profile y0 = kx (not blind):

| x | k = 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 64 | 256 | 1024 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2^18 | 0.870 | 0.889 | 0.894 | 0.903 | 0.919 | 0.961 | 0.965 | 0.966 | 0.882 | 0.967 | 0.968 | 0.971 |
| 2^20 | 0.865 | — | 0.901 | 0.914 | 0.943 | 0.900 | 0.935 | 0.912 | 0.965 | 0.974 | 0.949 | 1.007 |

24 random far windows at 2^20 (y0 in [2^21, 2^33]): mean 0.941, sd 0.045, 5th percentile 0.871. Random-sieve null at 2^20 (20 realisations): r3 = 0.911 ± 0.047, r5 = 0.944 ± 0.022, r7 = 0.957 ± 0.013.
At the origin all three ratios are low: (r3, r5, r7) = (0.870, 0.920, 0.952) at 2^18 and (0.865, 0.914, 0.926) at 2^20, against far windows (0.94–0.99, 0.97–1.0, 0.98–1.01).

Decomposition (hclass2.py, 2^20): the effect is in the variance, not in a class offset (z-scores of the class means are equal for 3 | h and 3 ∤ h in every window); it survives without prime powers (origin r3 = 0.848); the regression slope of E/√D on S(h) is small and of varying sign. Binned in h (hclass3.py bins): the origin's ratio is below the far window's in 15 of 16 bins of h, so the loss is spread over all h, not localised at small or large h.

Size check: the class 3 | h carries 46 % of e at the origin; a 9 % relative loss there is 4 % of e ≈ 0.9 % of D; with 5 | h and 7 | h the total is about 1.3 % of D, the size of the deficit measured in blocks 4–7.

Controls that fail for a known reason: with constant weight (prime indicator) the origin gives r3 = 1.43, and the pinned sieve (z-rough numbers, z = x^0.56, whose origin window is the primes above z) gives 1.38. Both come from the density gradient 1/ln n across [1, x], which the class-conditioned main term does not model and which enters E as an offset ∝ S(h). Λ-weights remove the gradient. A pinned sieve with z ≪ √x cannot show an origin effect over the whole window, because a fixed point acts only to the scale of the moduli; with z ≈ √x the pinned sieve is the primes.

## 5. Blind test at x = 2^22 (REG_r3_2e22.md, sha256 70c8eeab…, blind22.py)

| window | r3 | r5 | r7 |
|---|---|---|---|
| k = 0 | 0.9072 | 0.9300 | 0.9307 |
| k = 1/8 | 0.9099 | 0.9332 | 0.9389 |
| k = 1/4 | 0.9044 | 0.9375 | 0.9456 |
| k = 1/2 | 0.9235 | 0.9424 | 0.9570 |
| k = 1 | 0.9186 | 0.9491 | 0.9575 |
| y0 = 2^27 | 0.9681 | 0.9787 | 0.9740 |
| y0 = 2^29 | 0.9892 | 0.9753 | 0.9497 |
| y0 = 2^31 | 0.9670 | 0.9582 | 0.9862 |
| y0 = 10^9 | 0.9513 | 0.9787 | 0.9831 |
| y0 = 3·10^9 | 0.9404 | 0.9903 | 0.9820 |
| y0 = 5·10^9 | 0.9965 | 0.9801 | 0.9746 |

P1 (origin r3 < 0.90): FAIL (0.907). P2 (origin below k = 1/8, 1/4, 1/2, 1): 3 of 4, pass. P3 (origin below all six far windows): 6 of 6, pass. P4 (r5 < 0.95, r7 < 0.97, both below the far means 0.977 and 0.975): pass.
Registered verdict: FAIL (P1). What stands: at 2^18, 2^20 and 2^22 every window with k ≤ 1 has r3 in 0.86–0.92 and every far window has 0.94–1.00; the same ordering holds for r5 and r7. The threshold 0.90 was set from two octaves and was too tight; the origin is not the unique minimum (k = 1/4 is equal within noise).

## 6. What this says

- The origin deficit of blocks 4–7 has a model-free counterpart: in windows at or near the origin (k ≲ 1) the residual pair-count fluctuations E(h) lose variance in the classes h ≡ 0 mod 3, 5, 7 relative to the other classes, by 5–10 %, spread over all h. Far windows and random sieves do not show this. Its size accounts for the measured 1.0–1.4 % of D.
- Not the mechanism: per-class count rigidity (smooth in k, enters at order ln y), prime powers, the density gradient (removed by Λ), an offset of E proportional to S(h).
- Open: why the four-point correlations of primes at distance h with 3 | h are weaker near the origin. The classes with p | h are those where both members of a pair lie in the same class mod p. A derivation should start from the two-class decomposition R(h) = R_11 + R_22 (3 | h) against R_12 + R_21 (3 ∤ h) and ask what the explicit formula for L(s, χ_3) does to the variance of R_11 over h in a window that starts at 0.

Status: computed (sections 1–4 not blind); section 5 registered and run blind, verdict FAIL on the threshold clause, directional clauses passed. All numbers from the scripts in this folder.
