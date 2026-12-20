# Loop of 20 December 2026: the origin deficit without the model

Question (EXPERIMENTS.md, open question 1): the four-point energy of the primes in the window [1, x] is 1.0–1.4 % of D below the Hardy–Littlewood prediction, and only there (blocks 4–7). Is there a signature of this that needs no higher-order model?

Pipeline (own code, `origin2.py`): f = Λ on [y+1, y+x]; R(h) = Σ f(n)f(n+h) by FFT; main term conditioned on the residues mod W = 2310,
main_W(h) = Σ_a N_a N_{a+h} (W/x)(1 − h/x) S_{>11}(h), N_a = Σ_{n≡a} f(n); E_W = R − main_W; D(h) = Σ f(n)²f(n+h)²; h ≤ H = x/2.
e = Σ_h E_W²/Σ_h D. No three- or four-point terms are subtracted. Null: random sieve (one random class per odd prime ≤ z, weight 1 on odd survivors, truncated S_z), same pipeline. Machine: 2 cores, each window at 2^20 takes a few seconds.

Answer in one line: no. Every model-free statistic tried tonight either cannot resolve 1 % of D or is reproduced by the random sieve at matched density. The one that looked like a fingerprint (section 4) was the sieve model's density dependence (section 5). What stands is a constraint (section 6).

## 1. Raw residual energy: the origin is on the trend (origin2.py, origin3.py, data origin3_rows.tsv)

e of the window [kx, (k+1)x] divided by the mean of 12 far windows (k random in [300, 3000]):

| x | k = 0 | 1 | 2 | 3 | 4 | 8 | 16 | 64 |
|---|---|---|---|---|---|---|---|---|
| 2^14 | 0.260 | 0.430 | 0.512 | 0.567 | 0.566 | 0.630 | 0.789 | 0.813 |
| 2^16 | 0.299 | 0.455 | 0.589 | 0.561 | 0.636 | 0.666 | 0.690 | 0.800 |
| 2^18 | 0.364 | 0.514 | 0.585 | 0.613 | 0.621 | 0.711 | 0.769 | 0.862 |

This factor-3 movement is the ln-weight scaling of the off-diagonal terms (W1/D ∝ 1/ln²; the review in BLOK4_5_6 saw the same: 0.197 at the origin, 0.455 far). Against the regressor u = Hx/D the shifted windows (22 values of k from 1 to 2048, five octaves) follow a smooth curve; extrapolating it to the origin gives a residual between −2.5 and +5.6 % of D depending on the fit form (linear or quadratic in u), with per-window scatter 1.3–2.4 %. Without the exact higher-order model the origin cannot be resolved below about 3 % of D.

## 2. Count rigidity per class has no step at k = 2 (rigid1.py)

R(k) = mean over the 480 coprime classes a mod 2310 of (N_a − x/φ(W))² divided by the independent-weight model variance Σ_{n≡a}[(W/φ)ln n − (W/φ)²]; mean over x = 2^14..2^20:

| k | 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 256 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|
| R | 0.115 | 0.118 | 0.124 | 0.128 | 0.135 | 0.140 | 0.141 | 0.153 | 0.160 | 0.176 |

(se 0.01 each.) The primes' class counts are 6–9 times more rigid than the independent model everywhere; the profile is a slow ln k, not the deficit's step between k = 1 and k = 2. Class counts enter E_W only at order ln y per h (the linear part is conditioned away, the quadratic part is Σ_a δ_a δ_{a+h}·q/x = O(ln y)), so count rigidity is not the mechanism.

## 3. Smoothness across octaves (nest1.py, nullnest.py)

rms deviation of e from a quadratic in j over the nested windows [y0+1, y0+2^j], j = 14..20, in % of mean e:
origin 1.26; y0 = 2^20: 1.24; 2^22: 2.67; 2^24: 2.49; 2^26: 3.34; 2^28: 1.28; 10^9: 3.12; 4·10^9: 2.98.
Random sieve (z = 1024, 40 realisations): median 3.42, 10th percentile 2.00, minimum 0.69; adjacent nested octaves correlate only 0.0–0.4.
The origin is at about the 3rd percentile of the null, but so are the families anchored at 2^20 and 2^28. No origin-specific rigidity in this statistic.

## 4. Residual variance by class of h (hclass.py, hclass2.py, hclass3.py)

Within one window, r_p = v(p | h)/v(p ∤ h), v = Σ_{h in class, even} (E_W − mean)²/Σ D, cancels the window's weight scaling at first order.

r3 along the shift profile y0 = kx (not blind):

| x | k = 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 64 | 256 | 1024 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2^18 | 0.870 | 0.889 | 0.894 | 0.903 | 0.919 | 0.961 | 0.965 | 0.966 | 0.882 | 0.967 | 0.968 | 0.971 |
| 2^20 | 0.865 | 0.899 | 0.914 | 0.914 | 0.942 | 0.899 | 0.932 | 0.910 | 0.963 | 0.974 | 0.938 | 1.007 |

24 random far windows at 2^20 (y0 in [2^21, 2^33]): mean 0.941, sd 0.045. The same ordering holds for r5 and r7. The effect is in the variance, not in a class offset; it survives without prime powers (origin r3 = 0.848); it is spread over all h (origin below the far window in 15 of 16 bins of h). Controls: r4 = v(4 | h)/v(h ≡ 2 mod 4) and r9 = v(9 | h)/v(3 ∥ h), where S(h) does not change, are 0.99–1.01 in every window.

Blind test at x = 2^22 (REG_r3_2e22.md, sha256 70c8eeab…, blind22.py):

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

P1 (origin r3 < 0.90): FAIL (0.907). P2 (origin below k = 1/8, 1/4, 1/2, 1): 3 of 4. P3 (origin below all six far windows): 6 of 6. P4 (r5 < 0.95, r7 < 0.97, both below the far means 0.977, 0.975): pass. Registered verdict: FAIL on P1. The ordering near < far is real at 2^18, 2^20, 2^22; what it means is in the next section.

Two controls that fail for a known reason: constant weight (prime indicator) gives r3 = 1.43 at the origin, and the pinned sieve (z-rough numbers, z = x^0.56, whose origin window is the primes above z) gives 1.38; both from the density gradient 1/ln n across [1, x], which the class-conditioned main term does not model and which enters E as an offset ∝ S(h). Λ-weights remove the gradient.

## 5. The class ratio is the sieve model's density dependence (hclass4.py)

Random sieve at x = 2^20, 8 realisations per z (sd of one realisation after ±):

| z | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---|---|---|---|---|---|---|
| 1/ρ | 6.3 | 8.8 | 10.0 | 11.2 | 12.4 | 13.6 | 14.9 | 16.1 | 17.3 |
| r3 | 0.793 ± 0.031 | 0.854 ± 0.018 | 0.873 ± 0.019 | 0.895 ± 0.019 | 0.895 ± 0.040 | 0.919 ± 0.054 | 0.908 ± 0.046 | 0.950 ± 0.020 | 0.944 ± 0.020 |
| r11 | 0.862 | 0.903 | 0.942 | 0.959 | 0.969 | 0.981 | 0.983 | 0.988 | 0.988 |
| r13 | 0.825 | 0.875 | 0.911 | 0.918 | 0.938 | 0.954 | 0.955 | 0.958 | 0.971 |
| r4 | 0.999 | 0.999 | 1.000 | 1.001 | 1.002 | 0.998 | 0.997 | 0.999 | 0.998 |

(ρ = ½ ∏_{3≤p≤z}(1 − 1/p) is the survivor density; 1/ρ for z = 1024 was read from the z = 512 and 2048 rows.) The class ratios of the random sieve rise steadily with the sieve depth, i.e. fall with the density, while the controls r4, r9 stay at 1.

Prime windows at 2^20 with their effective density ρ_eff = (Hx/D)^{1/2} = 1/⟨ln n⟩:

| window | 1/ρ_eff | r3 | r11 | r13 | null r3 at this 1/ρ |
|---|---|---|---|---|---|
| k = 0 | 11.2 | 0.865 | 0.962 | 0.926 | 0.895 |
| k = 1/8 | 11.5 | 0.899 | 0.953 | 0.932 | 0.90 |
| k = 1/4 | 11.7 | 0.914 | 0.971 | 0.935 | 0.90 |
| k = 1/2 | 12.0 | 0.914 | 0.980 | 0.929 | 0.90 |
| k = 1 | 12.3 | 0.942 | 0.982 | 0.963 | 0.91 |
| k = 2 | 12.8 | 0.899 | 0.987 | 0.954 | 0.91 |
| k = 4 | 13.3 | 0.932 | 0.974 | 0.947 | 0.92 |
| k = 16 | 14.5 | 0.910 | 0.997 | 0.960 | 0.92 |
| k = 64 | 15.6 | 0.963 | 0.987 | 0.977 | 0.94 |
| k = 256 | 16.9 | 0.974 | 1.002 | 0.938 | 0.95 |
| k = 1024 | 18.0 | 0.938 | 0.981 | 0.981 | 0.95 |
| y0 = 10^9 | 17.9 | 0.965 | 1.009 | 0.954 | 0.95 |
| y0 = 4·10^9 | 19.1 | 0.959 | 0.993 | 0.961 | 0.95 |

The primes follow the null's density curve at every k within the single-window scatter (0.02–0.05), the origin included: origin 0.865 against 0.895 ± 0.019; across octaves the origin minus the density-matched null is −0.03 (2^20), −0.01 (2^18, 1/ρ = 11.5), +0.01 (2^22, 1/ρ = 14.3). The slope of the null, about 0.034 in r3 per unit of ln y, predicts the rise from k = 0 to k = 1 (Δ ln y ≈ 1.4) as +0.048; measured +0.049 at 2^18 and +0.077 at 2^20. The profile of section 4 is the window's prime density, which is 1/ln x near the origin and 1/ln y far away. Nothing in the class ratios is specific to the origin.

## 6. What stands

- Negative: the origin deficit of blocks 4–7 has no counterpart in the raw residual energy (resolution 3 % of D), in count rigidity, in nested-octave smoothness, or in the residual variance by class of h. Each of these is either dominated by the 1/ln scaling or reproduced by the random sieve at matched density.
- A constraint: at the origin the class 3 | h has, relative to the model at matched density, −0.01 ± 0.015 in r3 (mean of three octaves). A deficit of 1.2 % of D (about 6 % of e at the origin) concentrated in the 3 | h class would show as −0.09. So the deficit is not concentrated in the classes p | h for small p; it is spread over classes or sits in the classes p ∤ h.
- A tool: r_p is a sensitive, weight-free measure of the effective sieve depth of a window; it reads 1/ρ to about ±1 from a single window at 2^20.
- Lesson: a within-window ratio removes the weight scaling but not the density dependence of the higher-order terms; a null at matched density is needed before any class statistic is read as an anomaly. The registered threshold P1 was set from two octaves and the directional clauses P2–P4 were satisfiable by the density trend alone; the registration should have included the density-matched null as the comparison.

Status: computed, not blind (sections 1–3, 5); section 4's blind test is registered, run, and failed on its threshold clause. All numbers come from the scripts in this folder.

## 7. A random sieve as empirical reference, and the sieve-depth hypothesis (varsieve.py, varsieve2.py, varsieve3.py)

Idea: a random sieve whose depth grows with position like the primes' own (p acts on integers n ≥ p^{1/θ}), weight 1/ρ(n) with the exact expected density ρ(n) = ½∏_{p ≤ n^θ}(1 − 1/p), through the same pipeline, as a model-free HL reference for the origin window. Nested origin windows j = 14..20, 40 realisations (se of the mean after ±); far window [2^28, 2^28 + 2^20], 16 realisations.

| reference | origin 2^14 | 2^16 | 2^18 | 2^20 | far 2^20 |
|---|---|---|---|---|---|
| e primes | 0.1447 | 0.1733 | 0.2056 | 0.2280 | 0.5093 |
| depth n^0.5 (density 1.12/ln n) | 0.1545 | 0.1663 | 0.1888 | 0.2106 | 0.4616 |
| primes − sieve, % | −6.4 ± 0.8 | +4.2 ± 0.8 | +8.9 ± 0.5 | +8.3 ± 0.4 | +10.3 ± 0.6 |
| depth n^0.5615 (density 1/ln n) | 0.2076 | 0.2304 | 0.2600 | 0.2836 | 0.5336 |
| primes − sieve, % | −30.3 ± 1.1 | −24.8 ± 0.6 | −20.9 ± 0.7 | −19.6 ± 0.5 | −4.6 ± 0.9 |
| depth n^0.5 thinned to 1/ln n, weight ln n | 0.2169 | 0.2443 | 0.2714 | 0.3036 | 0.5305 |
| primes − sieve, % | −33.3 ± 1.5 | −29.1 ± 1.0 | −24.3 ± 0.6 | −24.9 ± 0.8 | −4.0 ± 0.8 |

No random sieve reproduces the primes: the residual energy of a random sieve rises steeply with its depth (0.21 → 0.28 at 2^20 between θ = 0.5 and 0.5615) and with Poisson thinning, so density and depth cannot be matched at once. The one robust contrast: against the density-matched references the primes are 20–25 % below at the origin and 4–5 % below in the far window. This is a property of the references, not a measurement of the deficit (blocks 4–7 compare with the full singular series, where far windows agree to 0.1 %).

Why the depth matters, and a mechanism for the origin deficit (hypothesis, not tested). For a random sieve the pair count over a full period is independent of the chosen classes, so the four-point covariances cancel over a full period; what survives in a window of length x are the incomplete periods of the primes p between √x and x. A prime p does independent sieving in a window only if the window reaches p², i.e. p ≤ √(max n). In [1, x] the primes p ∈ (√x, x) are redundant: every multiple of p below x is already composite. In a far window [y, y+x] the primes up to √y act independently. The HL model with the full singular series assigns the incomplete-period covariance of every prime to every window; at the origin the primes above √x contribute none. The deficit of 1.0–1.4 % of D would then be the four-point energy that HL attributes to primes p > √x. X35 cycle 3 measured this very quantity at x = 8192: the formal HL reference moves by 0.4–0.6 % of D (W = 210, 2310) between a sieve cut at x^0.56 and the full product. The profile in k follows from the effective depth √((k+1)x) of the window [kx, (k+1)x], which grows slowly; whether that reproduces block 7's fall between k = 1 and k = 4 depends on how fast the per-prime contribution falls with p, which is the thing to compute.

Next loop (concrete): with the block-4 engines (x34, x35), evaluate the HL prediction D(1 + T3 + T4) + K W1 at x = 10^8 with the singular series cut at z = √x and at z = ∞; register the prediction that the difference is 1.0–1.4 % of D with the sign of the deficit, and that for the window [kx, (k+1)x] the cut √((k+1)x) gives block 7's profile. If it does, the "origin deficit" is the redundancy of the primes above √x in the window [1, x], an exact statement about the sieve, not an anomaly of the primes.
