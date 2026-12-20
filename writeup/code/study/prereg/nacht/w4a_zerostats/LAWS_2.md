# W4a LAWS_2: HL form factor for COMPOSITE moduli (primitive characters), 2026-12-17
Registered before computing composite moduli of degree 13 (fresh test) and before inspecting K(m) of the composite
moduli of degree 11, 12 (those were computed at 02:02-02:12 inside test1112.txt for L6 of LAWS_1; only the pair ratio of
L6 is read from them by verdict.py; K(m) for composites has not been printed: secondary test, flagged).
Candidates since LAWS_1: 2 (composite HL form factor: registered as L7; Galois-power cross covariances: measured on
training, max deviation 3.6 SE at N = 8 among 36 cells, not clean, not registered).

## L7 (composite moduli d = P1...Pr squarefree, deg Pi >= 2, r >= 2; primitive chi, N = D - 2)
sum over primitive chi of |Psi(m,chi)+1|^2 = sum_{e | d} mu(d/e) phi(e) W_e(m),
W_1 = (Psi0_d + 1)^2, W_e = S2_d(m) + 1 + OD_e + 2 A1_e (e != 1),
OD_e = 2^m sum_{k != 0, deg k <= m-1-deg e} S(k e) (F2[t] HL singular series as in L2; zero unless t(t+1) | k),
A1_e = 2^(m - deg e) |e|/phi(e) if m - deg e >= 2 else 0; K(m) = that / (prod(|Pi| - 2) 2^m). Code: hlc.py.
Averaged over all composite moduli of degree D weighted by their primitive-character counts:
 D=11 (272 moduli): 1:1.5014 2:1.5302 3:2.2645 4:3.0657 5:4.5461 6:5.2496 7:6.8595 8:7.6935 9:8.9425 10:9.8047 11:10.5880
   12:10.2147 13:8.7187 14:9.1531 15:8.9725
 D=12 (572 moduli): 1:1.5006 2:1.5494 3:2.2637 4:3.1068 5:4.5257 6:5.2887 7:6.8267 8:7.6791 9:8.9142 10:9.8541 11:10.9609
   12:11.4328 13:11.3262 14:9.6826 15:10.2049 16:9.9464
 D=13 (1194 moduli): 1:1.5003 2:1.5570 3:2.2992 4:3.1190 5:4.5601 6:5.2655 7:6.8399 8:7.6569 9:8.8976 10:9.8384 11:11.0198
   12:11.8074 13:12.5246 14:12.2499 15:10.7437 16:11.1941 17:10.9862
Cells m = 1..D+4; z = (K_meas - K_pred)/SE_K, SE_K = sqrt((E|s|^4 - K^2)/(chars/2)).
Pass per D: chi2/dof <= 2 and max |z| <= 4; and chi2 of K = min(m, N) (CUE) >= 10 x chi2 of the prediction.
Training (D = 8, 9, 10): chi2/dof 0.55, 0.12, 0.15; max |z| 2.06, 0.98, 1.32; CUE chi2 2015, 8140, 31930.
