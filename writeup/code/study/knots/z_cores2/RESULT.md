# z_cores2: the cross terms between squarefree cores of the k ~ p near field

Scope: after 10a (own_1 = Hardy-Littlewood count of primes k +- m^2), derive the pair terms between any two cores and ask
whether the local terms sum to V. Cells A = [300000, 400000) (training), B = [450000, 600000) (fresh, registered).
Registered: PREDICTION.txt + PREDICTION.sha (20:51:07 UTC, before any Legendre symbol of cell B; predict.py uses none).
Code: cores2.py (per-core signed sums B_c(k), counts n_c(k), 16 prime groups; cores <= 210 individually, larger cores in four
buckets by the largest prime factor of the core), model.py (exact vs model, bootstrap), predict.py (model only), mf.py (sieve level).
NOTE: in model_*.log the "model" column of the cross terms lacks the factor 2 of ordered pairs; predict_*.json and the tables
below include it. Own terms are unaffected.

## Derivation (local Hardy-Littlewood; derived)
Column: S_k = sum_c (c/k) n_c(k), n_c = N_c^+ + (-1/k) N_c^- (10a). Given the residues of k at the small primes, the count of
primes at shifts s c m^2 is N_c^s(k) prod_q F_q with the PNT count N_c^s(k) = sum_m 2/log(k + s c m^2) (m even in class 1, odd
in class 3; window exact) and the local factor F_q = 1 - (-s c k/q)/(q-1) for q not dividing ck, q/(q-1) for q | c, 1 for q | k.
The symbol (cc'/k) = (ab/k) with cc' = g^2 ab equals prod_{q|ab} sigma_q (k/q), sigma_q = 1 (k = 1 mod 4) or (-1/q) (k = 3 mod 4),
times (2/k) when ab is even (class 1 only). Averaging over k (squarefree: P(q|k) = 1/(q+1), symbols independent across q):
  E_k[(cc'/k) n_c n_c'] = sum_{s,s'} [s s']^{class 3} E_k[N_c^s N_c'^s'] prod_q E_q, with
  E_q = 1 + (q/(q+1)) (s s' c c'/q)/(q-1)^2                         (q divides neither c nor c')
      = (q/(q+1)) q^2/(q-1)^2                                       (q divides both)
      = -(q/(q+1)) sigma_q q (-s' c'/q)/(q-1)^2                       (q | c only; symmetric for q | c' only)
  and the factor at 2 is 0 when exactly one of c, c' is even (class 1): E[(2/k)] = 0.
own_c = E[(cc/k) n_c n_c]/P, cross(c,c') = 2 E[(cc'/k) n_c n_c']/P. For c = c' = 1 this is 10a's formula.
Consequences: a selection rule (class 1: odd-even core pairs have zero cross term), a sign rule (q = 1 mod 4 in ab gives a
negative term, q = 3 mod 4 cancels between the two sides of a symmetric window), and own_c ~ N_c^2 ~ 1/c.

## Cell A (training): the local model reproduces every pair term between cores <= 30
own terms class 1 (exact, model): c=1 0.3176/0.3227, 2 0.1569/0.1608, 3 0.1740/0.1773, 5 0.0763/0.0790, 6 0.0858/0.0881,
7 0.0517/0.0538, 10 0.0375/0.0392, ..., 30 0.0202/0.0212, 210 0.0030/0.0033: model/exact 1.01-1.05 throughout (the model is
2-4 % high: independent-Poisson treatment of pairs within a core). Class 3 (even cores, N^+ - N^-): 8-40 % high.
cross terms class 1 (exact +- se, model): (1,5) -0.0684 +- 0.0044 / -0.0675; (3,15) +0.0377 +- 0.0022 / +0.0378; (2,10) +0.0336 +- 0.0019 /
+0.0336; (6,30) -0.0190 +- 0.0012 / -0.0187; (1,13) -0.0121 +- 0.0030 / -0.0130; (1,21) +0.0141 +- 0.0026 / +0.0128; (1,17) -0.0098 +- 0.0015 /
-0.0084; (1,2) -0.0034 +- 0.0067 / 0; (1,3) +0.0051 +- 0.0076 / +0.0063. 167 of 171 pairs within 2 s.e.; class 3: 21 of 21
((6,14) +0.0065 +- 0.0002 / +0.0065, (2,10) -0.0052 +- 0.0004 / -0.0053, (2,6) +0.0034 +- 0.0008 / +0.0032).

## Cell B (fresh, registered): 6 of 6 clauses pass
R1 own terms class 1, c <= 30: model/exact in [1.00, 1.06] for 17 of 19 (c = 26: 1.065, 29: 1.068). PASS.
R2 selection rule: 80 of 84 odd-even pairs c, c' <= 30 within 2 s.e. of zero (95 %). PASS.
R3 twelve largest predicted class-1 cross terms: 12/12 sign and 2 s.e. (pulls -0.7 to +0.4), five largest within 25 %: 5/5.
   (1,5) pred -0.0656 exact -0.0676 +- 0.0027; (3,15) +0.0368 / +0.0364 +- 0.0016; (2,10) +0.0326 / +0.0321 +- 0.0015;
   (6,30) -0.0182 / -0.0188 +- 0.0007; (1,13) -0.0126 / -0.0122 +- 0.0016. All 171 class-1 pairs: 166 within 2 s.e. PASS.
R4 class 3: 21/21 within 2 s.e.; (6,14) +0.0063 / +0.0063 +- 0.0001, (2,10) -0.0051 / -0.0049 +- 0.0003. PASS.
R5 series: exact cumulative (own + cross) over cores <= 210, class 1: 1.4518 (predicted [1.33, 1.55]); V_1 = 0.3369. The four
   bucket cross terms with the cores <= 210: -0.325, -0.344, -0.442, -0.243 (4/4 negative); corr(I, B_rough) = -0.28. PASS.
R6 sieve level: class 3 V_2^int = -0.1084 +- 0.0018 vs prime -0.1029 (within 0.03); class 1 V_2^int = 0.189 +- 0.012 in [0.15, 0.25],
   V_3^sieve = 0.313 +- 0.022 in [0.28, 0.40] (prime 0.337). PASS.

## What the series says (computed, both cells)
The local terms converge pairwise but their sum does not converge to V: exact cumulative over cores <= C (class 1, A/B):
C=1 0.318/0.309, 3 0.651/0.636, 10 0.859/0.843, 30 1.123/1.098, 70 1.297/1.275, 210 1.446/1.452; the model own series grows like
sum 1/c (N_c ~ 1/sqrt c) and the model cross terms among small cores total only -0.03. The remainder V - 1.45 = -1.1 sits in the
cross terms with cores that have a large prime factor: smooth (P+ <= 71) vs rough split: own_s 1.23/1.24, own_r 0.17/0.18,
cross -1.04/-1.08, corr(B_s, B_r) = -0.45/-0.46; corr(I, B_s) = +0.44, corr(I, B_r) = -0.29/-0.28 with the coherence index
I(k) = sum_{q <= 71} (q/k) log q/q. In class 3 everything is small (own_s 0.07/0.08, own_r -0.12, cross -0.06).
Interpretation: the direct-space (shift) square-pair count is the Rademacher part; the large negative cross between smooth and
rough cores is the character's periodicity (the same mechanism makes the full-window sum sum_j chi_k(j) small although its
square-pair count is ~ 7.8 W). It is not local: the local model gives O(1/Q) for a core with a prime factor Q, the data give O(1).
The convergent description is the dual one (Fourier modes l/k, pairs l l' = square, coherent because the window is centred on
k: phase e(j l/k) ~ 1 at j ~ k), i.e. 9ff's dual squares with the sieve.

## Sieve-level near field (mf.py; computed, k-s.e. on 1500 k)
V_z = pair term of the window sum over integers j = 1 mod 4 in the cell with no prime factor <= z, scaled to P. Class 1 (A/B):
z=2 0.196/0.189, 3 0.333/0.313, 5 0.421/0.376, 11 0.485/0.393, 31 0.486/0.420, 71 0.537/0.443, 293 0.588/0.500, 499 0.582/0.485,
primes 0.399/0.303 (subsample; full 0.356/0.337). Class 3: -0.116/-0.108 at z = 2 and -0.08 to -0.15 for every z (prime -0.104/-0.103).
So the integer window (no primes at all) already carries 55 % (class 1) and 100 % (class 3) of the near field, the sieve by 3 brings
class 1 to 90 %, and the sieve then overshoots by up to 0.2 before the primes; corr(A_z, S) rises from 0.50 (z = 2) to 0.95 (z = 499).
The integer-window value V_2^int is derivable exactly (Gauss sum, dual squares with the AP twist; not done here).

## Verdict
Derived and registered: every pair term between specific cores (own and cross), the selection and sign rules: 6/6 clauses, 166/171
and 21/21 pairs at the fresh cell. Not derived: the sum. The local series overshoots V by 1.1; the compensating cross terms are
the global (periodicity) part, concentrated between smooth and rough shifts, and belong to the dual side.
