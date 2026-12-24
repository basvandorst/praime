# z_synth: the near field as one synthesis formula vs window width, registered at x_c = 650000 (24 Dec 2026, 22:35-23:10 UTC)

Scratch only (fork). Files: synth_measure.py (per k: smooth/rough split of the Legendre column for primes p = 1 mod 4 and for the sieved
integers j = 1 mod 4 coprime to 105; 16 prime groups; mirror-pair counts), hl_pred.py (HL Q, C_HL, P per window), pieces.py (exact
decomposition V = own_sm + own_ro + X, integer analogues, Delta_ro, bootstrap), explore.py (regression S_ro^p on S_ro^int), predict.py
(synthesis), verdict.py; pieces_A.json, pieces_B_int.json, pieces_B.json, pred_A.json, pred_B.json, hl_A/B.json, logs, verdict.log;
PREDICTION.txt + PREDICTION.sha written 22:50:59 UTC before any Legendre symbol of a prime of the fresh cell (B_prime run started after).
Windows W_a(k) = [k(1-a/2), k(1+a/2)), a = 0.1, 0.3, 0.5, 1.0, 2.0, and L = [0, 4k); moduli k odd squarefree, k/x_c in [0.95, 1.05],
all of them (training 14185, fresh 26213); smooth = squarefree core of |p - k| is 7-smooth.

## 1. The synthesis (what the training cell x_c = 350000 showed; computed)
Exact split per k: V = own_sm + own_ro + X with own_part = E[S_part^2 - P_part]/P, X = 2E[S_sm S_ro]/P.  Regressing the primes' parts on
the sieved integers' parts over k (explore.py): S_part^p = alpha S_part^int + b_part + noise, with
  alpha_ro / delta = 1.01-1.08, alpha_sm / delta = 1.01-1.03 (delta = P/J = 0.33-0.35),
  b_sm = 0 (-0.0 to -0.6),  b_ro = -2.1, -6.6, -11.0, -23.8, -69.6, -82.0 (class 1) and -2.4, -7.1, -11.5, -24.5, -61.1, -85.1 (class 3):
  i.e. b_ro = -c P with c = 0.0015-0.0017 for a <= 1 (both classes identical), 0.0025 at a = 2, 0.0015 at L;
  noise variance = delta(1-delta) J_part within 3-10 % (binomial thinning).
So the primes' column is a symbol-blind thinning of the sieved-integer column plus ONE per-prime mean deficit of the rough part
(the 10f Delta_ro, now seen to scale with P and to be the same in both classes), and the mirror (Goldbach) pairs need no correction
(chi(-1)(C^ro - delta^2 C^int,ro)/P = 0.000 at every window: the sieved integers' mirror pairs already carry the Goldbach local factors).
Synthesis: V^syn = F_sm delta own_sm^int + delta own_ro^int + delta X^int + (2 b delta E[S_ro^int] + b^2)/P + 2 b delta E[S_sm^int]/P,
  b = -c P, c = 0.00165, F_sm = 1.04 (HL enhancement of the smooth own term; 10c's local model gives 1.01-1.05).
Training residuals (meas - syn): class 1: -0.04, -0.02, -0.04, -0.03 (a <= 1), -0.19 (a = 2), -0.09 (L); class 3: -0.02 x4, +0.01, -0.09.

## 2. Registered test at x_c = 650000 (verdict.log)
| window | V_1 meas | V_1 syn | diff | V_3 meas | V_3 syn | diff | X_1 meas/syn | own_sm,1 meas/syn | slope/delta (1,3) | b_ro/P (1,3) |
|---|---|---|---|---|---|---|---|---|---|---|
| a0.1 | +0.704 ± 0.041 | +0.673 | +0.03 | -0.138 ± 0.021 | -0.133 | -0.01 | -0.197 / -0.250 | 1.008 / 1.014 | 1.056, 1.041 | -0.00122, -0.00121 |
| a0.3 | +0.359 ± 0.025 | +0.358 | +0.00 | -0.171 ± 0.022 | -0.153 | -0.02 | -0.530 / -0.571 | 1.033 / 1.032 | 1.020, 0.987 | -0.00123, -0.00116 |
| a0.5 | +0.233 ± 0.019 | +0.244 | -0.01 | -0.160 ± 0.022 | -0.151 | -0.01 | -0.743 / -0.765 | 1.040 / 1.038 | 1.001, 1.030 | -0.00127, -0.00113 |
| a1.0 | +0.135 ± 0.021 | +0.157 | -0.02 | -0.139 ± 0.020 | -0.105 | -0.03 | -1.030 / -1.057 | 1.053 / 1.045 | 1.007, 1.048 | -0.00127, -0.00123 |
| a2.0 | -0.323 ± 0.020 | -0.174 | -0.15 | -0.107 ± 0.016 | -0.037 | -0.07 | -1.766 / -1.657 | 1.062 / 1.076 | 1.023, 1.012 | -0.00177, -0.00156 |
| L | -0.102 ± 0.019 | +0.117 | -0.22 | -0.148 ± 0.019 | +0.042 | -0.19 | -2.144 / -2.093 | 1.017 / 0.973 | 1.080, 0.997 | -0.00112, -0.00117 |

Clauses: (A) 8/12 within err; all 8 entries with a <= 1 pass (class 1 within 1 s.e.: +0.03, 0.00, -0.01, -0.02); a = 2 and L fail
as announced in the registration. (B) sign change of V_1 between a = 1 and a = 2: PASS. (C) X within tolerance 5/6 (a = 0.1 misses at
21 % vs 20 %). (D) slope/delta in [0.95, 1.10]: 12/12; b_ro/P in [-0.0022, -0.0011] for a <= 1: 8/8; class-independent b: 5/6.
(E) own_sm within 6 % of F_sm delta own_sm^int: 6/6. Refutation (any a <= 1 class-1 entry off by > 0.10, or slope outside
[0.9, 1.15] delta): not triggered. Tally 8/12 + 1 + 5/6 + 12/12 + 8/8 + 5/6 + 6/6 = 45 of 51 clauses.

## 3. What fails and why (computed)
The two failing windows are those where c is not the training constant: at a = 2, c = 0.0025 (training) / 0.0018 (fresh) and at L
c = 0.0015 / 0.0011, against 0.00165 assumed; the b^2/P term alone moves V by 0.1-0.15 there. c itself drifts between cells at
a <= 1: 0.0016 (x_c = 350000) -> 0.00123 (x_c = 650000), a 25 % change, so the "constant" is a slowly varying function of x and of the
window's reach toward small numbers (the per-prime deficit of the rough part relative to the sieved integers: 10f's last sieve step,
semiprimes with two large factors). With the measured c of each window the synthesis fits all 12 entries (by construction of the
regression, section 1); predicting c is the one open derivation.

## 4. Status of the near field (even and odd class, peak band)
Every bin of V_1(a), V_3(a) at the peak is predicted by: (i) the exact sieved-integer window column (10d: closed-form dual-square formula
for the total; the smooth/rough split exactly computable), (ii) binomial thinning at the prime density delta = P/J (PNT), (iii) one HL
enhancement factor of the smooth own term (F_sm = 1.04; derived in 10c's local model to 1.01-1.05), and (iv) ONE empirical constant,
the per-prime mean deficit c of the rough part (b_ro = -c P, c = 0.0012-0.0017, class-independent), which is 10f's Delta_ro.
With these the fresh-cell values at a <= 1 are reproduced to +-0.03 in both classes, the window dependence of the cross term
(-0.20 to -2.14) to 3-8 % (21 % at a = 0.1), and the sign change of V_1 between a = 1 and a = 2.  Labels: thinning law and
noise variance: computed (training), registered 12/12 + 8/8 (fresh); G, Q via HL: derived (Q_HL 0.321 vs own core-1 part inside
own_sm, mirror correction identically 0); F_sm: modelled; c: empirical, drifts 25 % between cells and fails at a = 2 and L.
