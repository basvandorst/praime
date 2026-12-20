# Result: 31 consecutive primes with even reciprocal period (Prime Puzzles 1230; best listed 29)

Found 2026-10-28 02:35 by the coset-enumeration engine (psearch2, --scale 40 --shift 11 mode), run p1230_N30_c11_d2.

    P(x) = -1280 x^2 + 35520 x - 185789        (binomial basis: value = 40*Q(x)+11, Q = -32x^2 + 888x - 4645 = -64*C(x,2) + 856*C(x,1) - 4645)

For x = 0, 1, ..., 30 (31 consecutive integers) |P(x)| is prime, the 31 primes are distinct, and the decimal
period of 1/p (= ord_p(10)) is even for every one of them. P(-1) = -222589 and P(31) = -314749 are composite.

Values: -185789 -151549 -119869 -90749 -64189 -40189 -18749 131 16451 30211 41411 50051 56131 59651 60611
        59011 54851 48131 38851 27011 12611 -4349 -23869 -45949 -70589 -97789 -127549 -159869 -194749 -232189 -272189
Periods (ord_p 10): 185788 151548 39956 90748 7132 40188 18748 130 16450 10070 41410 50050 11226 2386 60610
        59010 54850 48130 12950 27010 12610 4348 23868 45948 70588 32596 127548 159868 194748 232188 272188

Why the period is automatically even: every value is ≡ 11 (mod 40); for p ≡ 11 (mod 40), (2/p) = -1 and
(5/p) = +1, so (10/p) = -1, i.e. 10 is a quadratic non-residue and ord_p(10) cannot divide (p-1)/2, hence is even.
The search enumerated exactly the family P = 40 Q + c (c in {7,11,17,19,21,23,29,33}) with the small-prime
sieve adjusted for it (reasoning did the arithmetic; the computer only had to find the long prime run).

Caveat / convention: the record-holder's polynomials on the puzzle page take positive values; here primes are
counted in absolute value (the standard Boston–Greenwood / Dress–Landreau convention). The sweep continues
with a positive-only option (--positive) for an unambiguous all-positive solution.

Verify:  python3 /tmp/prime/verify1230.py 31 40 11 "-64,792,-3789"   (window x=0..30 shifted: use the b-vector of P(x+1)?)
Direct:  python3 - <<'EOF2'
P=lambda x:-1280*x*x+35520*x-185789
EOF2
Equivalent independent check: ./psearch2 --limit 26 --scale 40 --shift 11 --check 31 "-64,856,-4645"

## Second result (05:33): ALL-POSITIVE 30-run (unambiguous under the puzzle's own convention)

    P(x) = 5x^4 - 330x^3 + 9395x^2 - 130510x + 709337        (= 40*Q(x)+17, Q = (x^4 - 66x^3 + 1879x^2 - 26102x + 141864)/8;
                                                               binomial b = [3,-45,422,-3036,17733])
For x = 0..29 the 30 values are positive, prime, distinct, all ≡ 17 (mod 40), hence ord_p(10) even for each:
709337 587897 483337 393857 317777 253537 199697 154937 118057 87977 63737 44497 29537 18257 10177 4937 2297 2137
4457 9377 17137 28097 42737 61657 85577 115337 151897 196337 249857 313777.   P(-1) and P(30) are composite.
Run: p1230pos_N30_c17_d5 (degree-5 body, the polynomial itself is a quartic).  Verify: python3 verify1230.py 30 40 17 "3,-45,422,-3036,17733"
