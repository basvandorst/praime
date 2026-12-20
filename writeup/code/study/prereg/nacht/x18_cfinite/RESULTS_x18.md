# X18 results: a finite-x law for c? (2026-12-18, written about 00:15 UTC)

## Verdict in one line

No finite-x law emerged. What did emerge is a zero-parameter asymptotic value that replaces X16's
uniform-return assumption by an exact sub-window identity:

    c_win = 3b - (1/2) log 2 + 2 sum 1/|rho|^2 = 4 + (7/2) gamma - (1/2) log 2 pi - (5/2) log 2 = 3.36845

(computed numerically as 3.3685; the closed form assumes the -J/2 piece is exactly -(1/2) log 2, which holds to
4 digits).

It gets the h-profile and size right at small x (2^12..2^19). It is scale free, so it predicts a constant c and
cannot explain the large-x shortfall (ratio measured/c_win about 0.75-0.8 at x >= 1e8). No blind test was
registered (no law to test). No prime data were computed at any reserved x.

## 1. Theory (details in THEORY_x18.md)

* Exact: for every window (t, t+H], #pairs = (psi_I^2 - sum_I Lambda^2)/2. So the expected excess of the true pair
  count over HL is W(t,H) = V/2 + bH - J/2, with J(t,H) = int_t^{t+H} log s ds - (H log H - H) exact and V the
  variance of Delta over the window. W(0,H) = bH + V/2 is X16's sum rule. For t >> H, W -> 0 (MS). So the
  returned mass sits on pairs whose separation is comparable to their distance from 0. X16's uniform
  relative return (eps = 2b/x on every pair) violates the identity for every sub-window.
* V from all zeta zeros (diagonal, random phases, 100k zeros plus tail) is exactly scale free and reproduces the
  MS constant 1 - 2b at small H/t with no extra input (work/zdiag.py: V - (J - 2bH) = 0.002H at H/t = 0.001).
* Four-point excess, pairwise additive (X16's assumption, kept), is a fixed linear functional of the window
  totals (inclusion-exclusion over the parallelogram): c = int_0^1 I(theta) d theta. Checks: uniform W gives
  8b/3 = 3.2201 (X16 reproduced), origin-only gives 2b = 2.4151. The exact W gives 3.6226 (bH) - 0.3466 (-J/2)
  + 0.0924 (V/2; equal to X16's c_zeta) = 3.3685.

## 2. Checks on known data

Shape and size at small x, per-bin, exact HL (X1, 32 h-bins): amplitude A of the zero-parameter window profile
(theory A = 1), and rms of the residual (units D/32):

| log2 x | A window | rms window | A uniform (X16) | rms uniform | rms W1-form |
|---|---|---|---|---|---|
| 12 | 1.091 | 0.0338 | 1.120 | 0.0355 | 0.0985 |
| 13 | 1.104 | 0.0295 | 1.132 | 0.0342 | 0.0747 |
| 14 | 0.992 | 0.0152 | 1.018 | 0.0172 | 0.0629 |
| 15 | 1.014 | 0.0167 | 1.040 | 0.0200 | 0.0455 |
| 16 | 1.015 | 0.0146 | 1.040 | 0.0178 | 0.0409 |
| 17 | 0.974 | 0.0109 | 0.998 | 0.0134 | 0.0329 |
| 18 | 0.984 | 0.0108 | 1.009 | 0.0132 | 0.0288 |

The window profile beats X16's uniform profile at every k (rms 10-20 percent lower) with no free shape
parameter, and its size is right (A = 0.97-1.10).

Per-bin from X1's stratified T4 (the 32 strata are the 32 h-bins; Sigma ws*m reproduces d4_est to 1e-11;
chi2 with MC errors only, n = 32):

| log2 x | A window | chi2 window | A uniform | chi2 uniform | chi2 W1-form |
|---|---|---|---|---|---|
| 18 | 0.974 +- 0.029 | 35.3 | 1.015 | 143.3 | 111.5 |
| 19 | 0.963 +- 0.034 | 59.1 | 1.011 | 100.5 | 65.4 |
| 20 | 0.886 +- 0.036 | 41.2 | 0.946 | 48.9 | 88.0 |
| 21 | 0.790 +- 0.039 | 60.0 | 0.868 | 50.2 | 101.2 |
| 22 | 0.852 +- 0.045 | 54.2 | 0.943 | 34.9 | 106.2 |

The shortfall starts between 2^19 and 2^21, and as it appears the shape preference fades (uniform is as good
or better at 2^21-2^22). The data cannot tell whether the shortfall is a uniform amplitude loss or sits at
large h.

Totals, 20 known x (raw, X16 sigma convention): chi2 M_win 52.5, X16 c_th 43.7, c = 3: 15.8, X5 M_ab 7.4.
X15 dev-corrected (20 x): M_win 155, c = 3: 30.2, M_ab2 8.5. Ratio c_raw/c_win: 1.00, 0.96, 1.04, 1.01 at
2^16..2^19; 0.93-0.83 at 2^20..2^25; 0.70-0.95 (mostly 0.75-0.8) at 1e8..5.4e8 (work/ratio_raw.txt). So M_win
is already excluded on known data (like X16's value); registering it would not have been a real test.

## 3. Ruled out as the source of the x-dependence

1. Where the returned mass sits in position. The exact identity fixes the profile up to V, and V is scale free,
   so any such mechanism gives a constant c. The origin-localized limit (c = 2b = 2.415, close to the large-x
   data) is excluded by the exact -J/2 term (W(t,H) must be continuous in t/H).
2. zeta zeros (random phase, dilation averaged): scale free, +0.092, already in c_win.
3. Second-order (product) terms of the pair excess: O(x) in the window model.
4. Three-point and diagonal pieces: negligible.
5. Prime powers: b/sqrt(x) decays, while the measured deficit below c_win grows from about 0.2 (2^20) to 0.7
   (2^28-2^29).
6. Residue classes / L-function zeros within pairwise additivity (heuristic, sect. 5 of THEORY_x18.md): the
   per-modulus identity shows the excess is strongly biased to pairs with q | d (q = 3: 0.933 H against 0.604 H
   proportional). The -(1/2) H log q of HL and the +(1/2) H log q of the L-zeros cancel in pair counts but not in
   the four-point functional (window weights 3 vs 4 per unit). The net grows with log x with a positive sign
   (X15's K(Q0) growth), so c would rise with x: the wrong direction.

What is left: (a) a connected (non-pairwise) four-point correction, which none of the identities used here
constrains; (b) a bias in the HL T4 at large x (X17 is checking; for scale, at 3e8 hl7's d4_est and d4_strat
differ by 0.0056 in kappa = 0.42 in c). Everything above that uses T4 depends on hl7's T4 (x >= 2^20) or on
X1's hl4/hl4b T4 (per-bin tables) being unbiased.

## 4. Protocol, process and data

* No registration and no blind verdicts: no finite-x law to register, and the zero-parameter M_win is already
  excluded on known data. The reserved x (1.4e8, 1.8e8, 3.2e8) have NO prime data (energy5 was never run there).
* Theory files at fresh x (hl7, no prime data): hl/hl140000000.txt (seed 601, sha256 in hl/hl140000000.sha256).
  hl/hl180000000.txt (seed 602, finished 00:14 UTC as an orphan after the queue stop, moved and hashed by hand;
  the line "00:10:38 done 180000000" in hl/queue.log was written by the killed subshell, not by a finished
  run). 3.2e8 was not run. Nothing of mine is running.
* Incident: stopping the queue killed the wrong level of the script, so the hl7 run at 3.2e8 started and ran
  alongside the 1.8e8 run for about 1.5 minutes (two heavy processes, against the rule of one) before I
  killed it by PID. Its empty output was removed.
* Gate: recompiled energy5 at 4194304 gives kappa 0.262459914 (gate/e22.txt). Engines are byte copies (sha256
  hl7.c a97c87b2..., energy5.c c2a1ccd2...). energy5p.c (primes-only switch NOPP) was a diagnostic at 2^22
  only. It is confounded by theta's sqrt(x) density deficit and was not used.
* Scripts: work/wmodel.py (window functional, checks), work/zdiag.py (zero variance), work/wzero.py (c_win),
  work/kmodel.py (sharp-crossover variant, 3.280), work/prof18.py and prof2.py with binw.c (per-bin checks),
  outputs work/prof_exact_12_18.txt, work/prof_strat_18_22.txt, work/ratio_raw.txt, work/gtab.json (G(u) table).

## 5. Rigorous vs heuristic

Rigorous: the window identity; J; the parallelogram inclusion-exclusion; uniform -> 8b/3 and origin -> 2b as
exact consequences of the functional. Numerical but solid: V from the diagonal zero sum reproduces MS. Heuristic:
pairwise additivity of the four-point excess (inherited from X16); dilation averaging of the zeros; all of
item 6.
