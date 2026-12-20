# W3b Chowla in characteristic 2: registered laws, round 2

Registered 2026-12-17 01:22 UTC. State of disk: LAWS_1 test outputs eval_test.txt, sclass_test.txt (n = 23..26) and a
partial samp_27.txt exist but have NOT been opened or summarised (only test_run.log timestamps and a line count of
samp_27.txt were read). Nothing in this file uses them. The quantities below need new runs (`./chow n bias`,
`./chow n asl`) that have not been made for n >= 23.

Code hashes (sha256): chow.c 5149e7819b2ce407739d50da4fdbd2f2cee681b31027ec2299d841f65c142008 (registered LAWS_1
version kept verbatim as chow_reg1.c, hash 1751d7d8...); bias_agg.py f733379ad815939b79d3127217e738f8966e5ac4b98a750abaae198124c6ecc9;
lib.py c9b2b28ac63eb4c6ee70404ab5d7314b5b3b1c32f6e9217d3a89d97235cb840a.

## Where these come from
LAWS_1 S1 registered an unexplained variance excess (about 1.2) of C(n,h) for h fixed by sigma (t -> t+1) or by
rho (t -> 1/t). Mechanism found afterwards on training data (post hoc as a mechanism; the claims below are
predictions for unseen n):
(a) twisted pairs: if gamma in PGL2(F2) maps f to f + h (gamma f monic), then mu(f) mu(f+h) = mu(f)^2 >= 0. These f
    form an affine space of size about 2^(n/2) and add coherently: B_tw(h) = #{f : gamma f = f + h, f squarefree}.
(b) fixed subrings: Artin-Schreier theory. F2(t)/F2(w), w = t^2 + t, is the sigma-quotient; an irreducible P(w) of
    degree d splits iff Tr(alpha) = 0, i.e. iff its coefficient of w^(d-1) is 0, and the second coefficient is
    additive. Likewise F2(t)/F2(u), u = t + 1/t, is the rho-quotient (s = t/u gives s^2 + s = 1/u^2); P(u) splits iff
    Tr(1/beta) = 0, i.e. iff its coefficient of u^1 is 0 (P(0) = 1). Hence Liouville is a one-coefficient character
    on both fixed subrings, and mu(f) mu(f+h) is constant over sigma-fixed (rho-fixed) f when h is sigma-fixed
    (rho-fixed): B_fix(h) = sum over gamma-fixed f of mu(f) mu(f+h) adds with one sign.

## Exact laws (second stage: any violation is recomputed with an independent Python factorisation before it counts)
AS1. For every monic F in F2[w] of degree k: lambda(F(t^2+t)) = (-1)^(coefficient of w^(k-1) in F), and F(t^2+t)
     is squarefree iff F is squarefree. Training: 0 violations for k = 1..11 (n = 2..22). Test: n = 24, 26, 28 (k = 12,
     13, 14; all 2^k F) via `./chow n asl`.
AS2. For every monic F of degree k, writing F = u^j G with G(0) = 1: lambda(t^k F(t + 1/t)) = (-1)^(coefficient of
     u^(j+1) in F). Training 0 violations k <= 11. Test as AS1.
CH (consequence of AS1, stated for the record, not counted separately): for every H with deg H < k,
     lambda(F(w)) lambda(F(w) + H(w)) = (-1)^(coefficient of w^(k-1) in H) for all 2^k monic F of degree k. So Chowla
     fails with correlation exactly +-1 on the subfamily F2[t^2+t] (size 2^(n/2)) of monic degree-n polynomials.

## Numeric law (symmetric random model with the coherent terms removed)
B1. For h whose PGL2(F2) stabilizer is exactly {1, sigma}, and separately exactly {1, rho}, pooled over n = 23..26:
     Rmu = sum (C - B_tw - B_fix)^2 / sum 2 N2 m(h)  and  RL = sum (C_L - B_tw^L - B_fix^L)^2 / sum 2^(n+1) m_L(h)
     satisfy |R - 1| <= 3 sqrt(2/K) + 2^(-23/4), K = pooled class size. (m(h) as in LAWS_1 S1; m_L uses 1/2 for the
     non-sigma elements; B_tw^L counts all twisted f.) Raw ratios (without B) on training pooled 18..22: mu 1.24
     (sigma), 1.19 (rho); Liouville 1.46, 1.20. Corrected on training pooled 18..22: mu 0.962, 0.981; Liouville
     1.018, 1.006 (all inside the tolerance computed with the training K).
     Test: `./chow n bias biasN.txt` for n = 23..26, `python3 bias_agg.py test bias23.txt ... bias26.txt`.

Candidates in this round: 4 tried (B_tw only: undercorrects Liouville at even n; B_tw + B_fix: kept; palindrome law
for odd n: not examined; 3-cycle twisted pairs: included, negligible). Registered: AS1, AS2, B1 (3).
