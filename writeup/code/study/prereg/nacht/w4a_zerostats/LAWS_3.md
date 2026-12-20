# W4a LAWS_3 (2026-12-17): local-obstruction sign flip in the one-level density; exact 3-point law
Registered before: (a) launching prime moduli of degree 14 (sample: every 3rd prime of degree 14 in zsp3 enumeration
order, zsp3 14 14 test14p.txt 1 3), (b) inspecting E s_m for m >= D at D = 12 (test1112.txt exists; only m <= 5 were read
for L1) and D = 13 (test13p.txt still computing at registration). D = 14 is the clean test; D = 12, 13 secondary.
Candidates since LAWS_2: 2 (L8, L9), both registered. Training checks: D = 8, 9, 10 (train10.txt, train10_t3.txt).

## L8 (one-level density at m = D, D+1: primes = 1 mod P of degree D, D+1 do not exist over F2)
Exact identity for prime P: E_{chi != chi0} s_m = -(Phi A1(m) + Phi - Psi0(m) - 1)/((Phi-1) 2^(m/2)), A1 = sum over
f = 1 mod P, deg f = m of Lambda(f). Over F2, f = 1 + kP is divisible by t unless t | k and by t+1 unless (t+1) | k,
so A1(D) = A1(D+1) = 0 (exact up to the single all-ones prime and t-power cases), and HL gives A1 = 2^(m-D)(Phi+1)/Phi
for m >= D+2. Hence E s_D ~ 0, E s_(D+1) ~ +2^(-(D+1)/2) (SIGN FLIP; trivial-zero/WCUE picture gives -2^(-m/2) resp. 0),
and E s_m ~ -2^(-m/2) again for m >= D+2. Predictions:
 D=12: 12:-0.00004 13:+0.01106 14:-0.00781 15:-0.00552 16:-0.00391 17:-0.00276 18:-0.00195 19:-0.00138 20:-0.00098
       21:-0.00069 22:-0.00049 23:-0.00035 24:-0.00024 25:-0.00017
 D=13: 13:-0.00001 14:+0.00782 15:-0.00552 16:-0.00391 ... (same as D=12 for m >= 15)
 D=14: 14:-0.00001 15:+0.00553 16:-0.00391 17:-0.00276 18:-0.00195 19:-0.00138 20:-0.00098 21:-0.00069 22:-0.00049 ...
SE(Re s_m) = sqrt(K(m)/2 / (chars/2)) with K(m) measured.
Pass: (i) |z| <= 3 at m = D and m = D+1 for each available D; (ii) inverse-variance combination over available D of
Re E s_(D+1) is > 0 with z >= 4 against 0 and z >= 8 against -2^(-(D+1)/2); (iii) m in [D+2, 25]: chi2/dof <= 2 per D.
Training: D=8: 8:-0.0015/+0.0005 9:+0.0449/+0.0449; D=9: 9:-0.0006/0.0002 10:+0.0315/+0.0315; D=10: 10:-0.0002/0.0001
11:+0.0217/+0.0222 (SE 0.028, 0.016, 0.009).

## L9 (exact 3-point law; non-random size: CUE gives 0)
For a <= b, a + b < D: E[s_a s_b conj(s_(a+b))] = -[Phi (1 + T(a,b)) - (2^a+1)(2^b+1)(2^(a+b)+1)] / ((Phi-1) 2^(a+b)),
T(a,b) = sum_{e | gcd(a,b)} pi(e) e^3 (prime-power triples f = Q^i, g = Q^j, fg = Q^(i+j)). Leading sizes:
(1,1) -> -3/4, (2,2) -> -11/16, (3,3) -> -57/64 (squares of the degree-3 primes). D=14 values: laws3_pred.txt
(e.g. 1,1:-0.74936 1,2:-0.37399 2,2:-0.68592 3,3:-0.88566 4,4:-0.7753...).
Pass: every (a,b) with a+b < 14 at D = 14 within 1e-6 absolute (real part) and |imag| <= 1e-6.
Training: D = 8, 9, 10 all cells match to 4 printed digits.
