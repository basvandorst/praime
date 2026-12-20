# W4a LAWS_1: zero statistics of Dirichlet L-functions over F2[t] at fixed q = 2
Registered 2026-12-17 (UTC time in sha256 file mtime), BEFORE any computation on degree >= 11.
Training: all squarefree moduli (prime factors of degree >= 2) of degree <= 10 (train10.txt, zs.c).
Objects: for a primitive character chi mod d, deg d = D, L(u,chi) = (1-u) prod_{j=1..N} (1 - sqrt2 e(x_j) u), N = D-2.
x_j in [0,1) are the unitary zero angles; s_m = sum_j e(m x_j); K(m) = E|s_m|^2; family average over primitive chars.
Test set: prime moduli of degree D = 11, 12 (N = 9, 10) (all characters, lifts included), composites of degree 11, 12
(L6 only), and prime moduli of degree 13 (and 14 if time) for L2-L5.
SE conventions: chi and conj(chi) give mirrored zero sets, so n_eff = (number of chars)/2 for every statistic.
SE_K(m) = sqrt((E|s_m|^4 - K^2)/n_eff). Pair counts: n_pairs_eff = chars * N(N-1)/4. NN gaps: n_eff = chars*N/2.

## Candidate tally at registration
Tried on training: CUE(N) (rejected everywhere: trivial-zero hole, trace law, super-repulsion), WCUE(N) = CUE weighted by
|det(1 - U/sqrt2)|^2 = (N+1)-point Coulomb gas with the trivial zero frozen at r = 2^(-1/2) (explains hole and E s_m,
fails on spacing), exact orthogonality moments, Hardy-Littlewood (HL) form factor for m > D, HL beyond m > 2D (training
outliers up to 4 sigma at D = 8, 9: NOT registered), pair-correlation and NN small gaps from HL, composite ordering,
Galois-power cross correlations (measured, not registered). Candidates tried 9, registered 6 (L1-L6).

## L1 (exact controls, theorem-level; they size the non-random features)
For prime modulus P of degree D, Phi = 2^D - 1, averages over all Phi - 1 nontrivial chars:
  E s_m = -2^(-m/2) + 2^(m/2)/(Phi-1) for 1 <= m < D  (trivial zero; CUE: 0)
  K(m) = [Phi (S2(m)+1) - (Psi0(m)+1)^2] / ((Phi-1) 2^m) for 1 <= m <= D, S2 = sum_{e|m} e^2 pi(e), Psi0 = 2^m
    (minus the P-power terms when D | m); e.g. K(1) = (3Phi-9)/(2(Phi-1)) ~ 3/2 (CUE 1), K(2) ~ 7/4 (CUE 2)
  E|s_1|^4 = (15 Phi - 81)/(4(Phi-1)) ~ 15/4 (CUE 2);  E|s_1|^6 = (93 Phi - 729)/(8(Phi-1)) ~ 93/8 (CUE 6)
    (Tr U = -(1 + chi(t) + chi(t+1))/sqrt2: a 2-step random walk plus 1, hard wall |Tr U| <= 3/sqrt2)
Pass: relative error <= 1e-6 at D = 11 and 12, every m listed.

## L2 (HL form factor; conjecture-based prediction, no zeros used)
K(m) for prime moduli = [Phi (S2 + OD + 2 A1 + 1) - (Psi0+1)^2]/((Phi-1) 2^m), with the off-diagonal from twin-type sums
OD = 2^m * sum_{k != 0, deg k <= m-D-1} S(kP), S = F2[t] Hardy-Littlewood singular series: S(h) = 0 unless t(t+1) | h,
else 4 C prod_{Q | h, deg Q >= 2} (|Q|-1)/(|Q|-2), C = prod_{deg Q>=2} |Q|(|Q|-2)/(|Q|-1)^2 = 0.832878; A1 = 2^(m-D)(Phi+1)/Phi
for m >= D+2 else 0. Consequences: K ~ N+1 at m = D-1, D, D+1 (CUE/WCUE: N), K = N at D+2, K ~ N+0.33 at D+3, ...
Predicted values (hl.py, mean over primes of degree D):
 D=11: m=12 9.8771 13 8.9996 14 9.2769 15 8.9838 16 8.9549 17 9.0808 18 8.9623 19 9.0080 20 8.9823 21 9.0078 22 9.0017
 D=12: m=13 10.9989 14 9.9446 15 10.3207 16 9.9631 17 9.9868 18 10.0606 19 9.9828 20 9.9984 21 9.9921 22 10.0041
       23 9.9973 24 10.0025
 D=13: m=14 11.9441 15 10.9887 16 11.3000 17 10.9949 18 10.9665 19 11.0808 20 10.9727 21 11.0077 22 10.9879 23 11.0098
       24 10.9945 25 11.0002
Cells tested: m in [D+1, min(2D, 25)]. z = (K_meas - K_pred)/SE_K.
Pass per D: chi2/dof <= 2 and max |z| <= 4. Discrimination clause: over m in [D-1, min(2D,25)], chi2 of K = N (CUE) and of
WCUE are each >= 10 x chi2 of the prediction.

## L3 (short-range pair correlation from L2; prediction)
F(delta) = fraction of ordered zero pairs (same L-function) with circular distance < delta, delta = b/200 (PC histogram bins)
F = [2 delta N(N-1) + 2 sum_{m=1..25} (K(m)-N) sin(2 pi m delta)/(pi m)] / (N(N-1)), K = L2 prediction (K = N beyond 25).
 D=11 (N=9):  b=7  HL 0.00561 (CUE 0.00784, WCUE 0.00863); b=13 HL 0.03820 (0.04199, 0.04516); b=22 HL 0.13721 (0.13413, 0.13877)
 D=12 (N=10): b=6  HL 0.00455 (0.00608, 0.00659); b=12 HL 0.03668 (0.03982, 0.04230); b=20 HL 0.12339 (0.12154, 0.12506)
 D=13 (N=11): b=5  HL 0.00331 (0.00427, 0.00458); b=11 HL 0.03396 (0.03663, 0.03856); b=18 HL 0.10842 (0.10744, 0.11018)
Pass: |F_meas - F_HL| <= 3 SE_F + 0.02 F_HL for every cell, SE_F = sqrt(F/n_pairs_eff); and at the smallest b,
|F_meas - F_CUE| > 5 SE_F (super-repulsion: fewer close pairs than CUE, i.e. not random).

## L4 (nearest-neighbour small gaps from the pair function; prediction)
P_NN(s < s0) (s = N * gap to next zero counterclockwise) = (N-1)/2 * F(s0/N) with F from L3 formula:
 D=11: s0=0.2 0.00538, 0.4 0.04772, 0.6 0.16439   (CUE sim P(s<0.4) 0.06135, WCUE 0.06687)
 D=12: s0=0.2 0.00589, 0.4 0.04961, 0.6 0.16504   (CUE 0.06130, WCUE 0.06626)
 D=13: s0=0.2 0.00630, 0.4 0.05121, 0.6 0.16597   (CUE 0.06149, WCUE 0.06543)
Pass: |meas - pred| <= 3 SE + 0.03 pred, SE = sqrt(p/n_eff), n_eff = chars*N/2, each cell.

## L5 (hole at the trivial-zero direction = Coulomb charge, WCUE)
h = N * (distance from angle 0 to the nearest zero), clipped at 2; mean over chars.
 WCUE (cue300k sim): N=9 0.4640, N=10 0.4537, N=11 0.4445 (sd ~0.28, n_eff ~77k); CUE 0.2946-0.2952.
Pass: |h_meas - h_WCUE| <= 3 SE_comb + 0.008 and (h_meas - h_CUE)/(h_WCUE - h_CUE) >= 0.95.
(Training residual h_meas - h_WCUE: -0.0007, -0.0049, -0.0040 at N = 6, 7, 8.)

## L6 (composites are more repulsive than primes)
ratio R(N) = F_composite(b) / F_prime(b) at the smallest L3 bin (b = 7 at N=9, b = 6 at N=10).
Training: 0.45, 0.61, 0.73 at N = 6, 7, 8 (at b = round(0.3/N/0.005)).
Pass: R(9) in [0.70, 0.92] and R(10) in [0.72, 0.95] and R(10) >= R(9) - 0.02.
