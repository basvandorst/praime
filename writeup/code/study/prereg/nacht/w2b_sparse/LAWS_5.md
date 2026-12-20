# W2b round 5 (registered 2026-12-17 00:16 UTC; test set below not computed yet)

Context: G1 (LAWS_2) failed out of sample: 102 confirmed violations, all from the only two g with training
period 4 (t^7+t^4+t+1 and t^7+t^6+t^3+1). Cause: the detection rule compared parities only where both rows were
squarefree; non-squarefree rows recur with period 6 there and masked the true period 24 (the other 67 g: 0
violations in ~18,500 checks). G2a failed (17 of 51 got a period <= 180, predicted >= 26); G2b passed.

Fixed rule (strict): P is a period iff for all n >= 60 with n, n+P in the data, the squarefree status agrees and,
when squarefree, the parity of r agrees; at least 2P checked pairs. Strict periods on n = 60..600
(fixedg_periods2.json 9c45bfcb85c582878f54b08a11715a622b782cd25417680a2580fb30daea1671, fixedg_periods2.py
a7fabfe6ad46578525924a92c46a08043c98cfddfe566fb9c1ccbb9a5db681c4): 96 of 120 g have one <= 180:
P in {8:17, 16:4, 24:22, 40:2, 48:3, 56:21, 80:1, 112:2, 120:12, 168:12}.

Test set FG2 = `python3 gen_fixedg_test2.py | ./fpat stdin` (gen_fixedg_test2.py
c87ef8371e3f6273d8336bb751cd785dbacf11ce5194a2ea84e180156119f4e1), n = 601..900 for the 96 g.

G1S (exact). For all 96 g and n = 601..900: squarefree status and parity of r of t^n + g equal those at
n - jP (largest such value <= 600). 28,800 predictions. Pass iff 0 violations (second stage: pyddf.py).
G3 (structure of the periods). Every strict period is 2^a * m with a in {3, 4} and odd m dividing 2^d - 1 for
some d <= 6 (all 96 satisfy this now: m in {1, 3, 5, 7, 15, 21}). Re-detected on n = 60..900 (P <= 280), the
period of each of the 96 g is unchanged, and any new period found for the other 24 g is of the same form
(m may then be any divisor of 2^d - 1, d <= 12).

Running total: about 36 tried, 28 registered.
