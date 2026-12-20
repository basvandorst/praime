# W2b round 6 (registered 00:19 UTC; test data for it not computed yet)

Hashes: gperiod_formula.py 3ff6628cadd57eda495f259382eb0d92e19b205f3d16347e19ae4c5246d687f3, hset.json 32616ea422a59a903ce90649df48af78186acdd5c126c157733322aaa19981bb,
gen_hset.py b9af9ed5cbfc67fa4ab291b3748532ca02524c8453d851304b15a555e530beb8, gen_hset_test.py e035ba4461e76f0725bf8ffea6dd26ba9142c6b3c8c5dc0eaad624d828e34a1f.

Mechanism (derived, then checked on the 120 training g): for f = t^n + g, t f' - n f = t g' - n g, so the
discriminant is governed by Res(f, t g' - n g) = prod over roots b of h_n = t g' - n g of (b^n + g(b)); mod 2,
h_n is t g' (n even) or t g' + g (n odd). Its roots are roots of unity of order ord(b), so b^n mod 8 is periodic in n
with period ord(b) * 2^k. Define L(g) = lcm of ord_t over the irreducible factors (other than t) of t g' and of
t g' + g in F2[t]. On the 96 g with a strict period <= 180 on n = 60..600: odd part of P divides L in 96/96 and
equals L in 95/96; P / oddpart in {8, 16} (86 and 10 cases). The 24 g without a period <= 180 all have
L >= 31 (8L >= 248): consistent.

Test set HS = `python3 gen_hset_test.py | ./fpat stdin`: 70 new random g (seed 9, deg 3..12, not among the
120, all factors of t g', t g' + g of degree <= 14, 16 L <= 336; L distribution 1:8, 3:10, 5:5, 7:15, 9:1, 15:21,
21:10), n = 60..700; plus the 8 old g with L in {31, 35}, n = 601..900 (combined with existing n <= 600 data).

H1 (exact). For each new g and every n in [60, 700 - 16L]: squarefree status and parity of r agree at n and
n + 16L. Pass iff 0 violations over all 70 g.
H2. For new g with L <= 9 (16L <= 144): minimal strict period P on [60, 700] (>= 2P checked pairs) has odd part
exactly L for >= 90% of them, and P / L in {8, 16} for all of them. Every period found for any new g divides 16L.
H3. Each of the 8 old g with L in {31, 35}: status and parity agree at n and n + 16L for all n in [60, 900 - 16L]
(0 violations), and at least 6 of the 8 have 8L as a strict period on [60, 900].

Running total: about 37 tried, 31 registered.
