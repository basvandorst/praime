# W6b LAWS_1: gaps between F2 irreducibles in integer (bit-string) order

Registered 2026-12-17 (UTC, see file mtime and LAWS_1.sha256). Single stage.
Training: degrees n <= 24 (all data files train_*.txt). Test: n = 25, 26, 27, 28, none computed
before this file; test data will be produced afterwards by `./irr n > test_n.txt` (frozen irr.c).
Evaluation: `python3 laws.py n count test_n.txt pred/m{n}_D10.txt pred/m{n}_D11.txt pred/m{n}_D1.txt`
(frozen laws.py). All frozen inputs and their sha256 are in pred/frozen.sha256 (its own hash below).

## Objects
f monic of degree n over F2, N(f) = f(2) in [2^n, 2^(n+1)). Irreducible counts from the Moebius formula
(pred/mobius_counts.txt), rho = count / 2^n. S(h) = F2[t] Hardy-Littlewood singular series of the shift
polynomial h (XOR): S(h) = 4 B [t(t+1) | h] prod_{P | h, deg P >= 2} (|P|-1)/(|P|-2),
B = prod_{deg P >= 2} |P|(|P|-2)/(|P|-1)^2 = 0.83287838... Table: hl_tables.txt (stab.c, exact S for deg h < 24).

Derived theory facts (no data):
* T(k) = sum_{0 != deg h < k} S(h) = 2^k - k - 2 + eps_k, |eps_k| < 0.02 for k >= 4 (computed k <= 16 exactly).
* R(d) = E_x S(x XOR (x+d)) (integer shift d, carries averaged exactly with geometric carry runs).
  C(H) = (2/H) sum_{d<H} (H-d)(R(d)-1) = -(log2 H + c(H)), c(H) in [0.10, 0.25] for H >= 16, about 0.21 for
  large H (aligned analogue: c = 1).

HL_D model: candidates = degree-n polys coprime to every irreducible of degree <= D; each candidate
irreducible independently with p = count / #candidates. Its k-point functions are S_D(H)/n^k, i.e. the
HL k-tuple conjecture with the singular series truncated at degree D. Primary D = 10 (fixed, below n/2 - 2
for every test n), alternative D = 11 used only to size the truncation error, D = 1 = plain Cramer with
the parity constraints (f(0) = 1, odd weight) as a baseline. All model numbers are computed without any
degree >= 25 irreducibility data (model.c sieves only by degree <= D). Key numbers in pred/summary.txt.

## Laws (per test degree n unless stated)

A1 aligned window variance (Keating-Rudnick / HL pair sum). Windows [j 2^k, (j+1) 2^k), H = 2^k, k = 3..n-10:
  V = H rho (1 - rho) + H rho^2 (T(k) - (H-1)) ~= H rho (1 - rho (k+2)).
  Clause: |V_obs/V - 1| <= 3 sqrt((2 + 1/(H rho))/2^(n-k)) + 2^(-n/4).
  Pass per n: failures <= max(1, ceil(0.05 x #clauses)).
A2 sliding (unaligned, all offsets) window variance, H in {16,24,32,64,100,128,256,300,512,1000,1024,4096}:
  V = H rho (1 - rho) + 2 rho^2 sum_{d<H} (H-d)(R(d) - 1).
  Clause: |V_obs/V - 1| <= 3 sqrt((2 + 1/(H rho)) 2H/2^n) + 2^(-n/4). Same pass rule.
A2p Poisson rejected: for aligned k >= 5 and sliding H >= 64, |V_obs/(H rho) - 1| exceeds the clause tolerance.
A3 carry excess: (V_sl(2^k) - V_al(k)) / (H rho^2) = (k+1) - (log2 H + c(H)) ~= 0.74..0.90 (exact values in
  summary), k in {4..10, 12}, k <= n-10. Tolerance 3 sqrt(se_al^2 + se_sl^2) + 2^(-n/4) V_al (variance units).
A3s carry sign: V_sl(2^k) > V_al(k) for every such k (unaligned windows fluctuate more than aligned ones).
B1 gap histogram vs HL_10 model, bins 2,4,..,58 | 60..190 step 10 | 200 | 260 | 350 | inf (45 dof):
  chi2 <= dof + 3 sqrt(2 dof) + 2 chi2(D11 vs D10, rescaled to the observed gap count).
B1c plain Cramer (D = 1) histogram chi2 > 10 x the B1 tolerance.
B2 gap variance and lag-1 correlation of consecutive gaps vs HL_10 (predicted corr1 = -0.0348, -0.0335,
  -0.0317, -0.0305 for n = 25..28; plain Cramer about -0.002). Tolerances 3 var sqrt(8/N) and 3/sqrt(N),
  each + 2 |D11 - D10|.
B3 lag-2 correlation vs HL_10 (predicted -0.0184, -0.0176, -0.0166, -0.0160), tol 3/sqrt(N) + 2|D11-D10|.
C1 largest gap: u = 1 - exp(-E_10[#gaps >= G_obs]) in [0.005, 0.995]. 99% intervals: n=25 [254, 380],
  n=26 [276, 416], n=27 [304, 450], n=28 [332, 482] (model medians 290, 318, 346, 376). Pass: all 4 degrees.
C2 anti-Granville: the observed largest gap lies below the plain-Cramer (D=1) median (334, 364, 396, 428),
  i.e. u_1 > 0.5, in at least 3 of the 4 test degrees (training: 8 of 9 for n = 16..24, n = 24 the exception).
D1 consecutive residue transitions (Lemke Oliver-Soundararajan analogue) for f mod t^2, t^3, t^4 (bits 1..3)
  and f mod t^2+t+1: chi2 of the observed transition matrix vs HL_10 <= dof + 3 sqrt(2 dof) + 2 chi2(D11 vs D10).
D2 same-class rate of consecutive irreducibles vs HL_10 (e.g. n=28: t^2 0.4527, t^3 0.1893, t^4 0.0707,
  t^2+t+1 0.2695, versus 0.5, 0.25, 0.125, 0.333 for independence), tol 3 sqrt(s(1-s)/N) + 2|D11-D10|.
E1 window shape: skewness and excess kurtosis of sliding counts, H in {16,24,32,64,100,128}, vs HL_10;
  tol 3 x (Poisson-moment SE with N_eff = 2^n/(2H)) + 2|D11-D10|. Pass per n: at most one H fails.
F1 carry depth: for gaps with g/n in [2,8), the depth = top bit of N XOR N' (bins L..L+3, >= L+4,
  L = floor(log2(c n))) vs HL_10, chi2 <= dof + 3 sqrt(2 dof) + truncation term (24 dof).

Overall pass of a family = pass at all 4 test degrees (C2: as stated).

## Training record (code-checked, lesson 2)
A1/A2 at n = 14..24: 1 failing clause of 87 (n=22, k=9). Families B..F at n = 23, 24 (D10/D11) and at n = 22
(D8/D9 stand-in): all pass except C2 at n = 24. C1 percentiles n=16..24 (D6/D8/D10): 0.12, 0.78, 0.70, 0.97,
0.42, 0.44, 0.97, 0.89, 0.04. Plain Cramer chi2 at n=24: 11703 / 45 dof vs HL_10 37.9.

## Candidates tried vs registered
Tried: 14 (HL aligned var; HL sliding var; Poisson var [rejected in training -> registered as alternative];
carry excess; closed form for c(H) [no clean constant, not registered]; plain Cramer gaps [rejected -> baseline];
HL_D model with D = 6, 8, 10, 12 [D = 12 at n = 24 is the exact sieve, discarded]; lag-1; lag-2; residue
transitions; same-class rates; window shape; max gap vs HL_D; max gap vs plain Cramer direction; carry depth of
large gaps [no visible signal beyond the model, registered only as model check]).
Registered: 15 families (A1, A2, A2p, A3, A3s, B1, B1c, B2var, B2corr, B3, C1, C2, D1, D2, E1, F1 = 16 items).

## Frozen inputs
pred/frozen.sha256 sha256: see LAWS_1.sha256 (second line).
