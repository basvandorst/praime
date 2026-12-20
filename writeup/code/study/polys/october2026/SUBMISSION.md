# Draft submission to primepuzzles.net (Carlos Rivera) — puzzles 1230 and 1135

Subject: Puzzle 1230 (30 and 31) and Puzzle 1135 (30): two new polynomials

Puzzle 1230. Observation: if every value of P is ≡ c (mod 40) with c in {7, 11, 17, 19, 21, 23, 29, 33}, then (10/p) = −1
for every prime value p, so 10 is a quadratic non-residue and ord_p(10) cannot divide (p−1)/2; the period of 1/p is even
automatically. Rebert's 740n²−100n+3943 is of this kind (all values ≡ 23 mod 40). Searching only such polynomials gives:

  (a) P(n) = 5n⁴ − 330n³ + 9395n² − 130510n + 709337, n = 0..29: 30 consecutive distinct positive primes, all ≡ 17 (mod 40),
      each with even period. P(−1) = 337·2521 and P(30) = 43·9059.
      Values: 709337 587897 483337 393857 317777 253537 199697 154937 118057 87977 63737 44497 29537 18257 10177 4937 2297 2137
              4457 9377 17137 28097 42737 61657 85577 115337 151897 196337 249857 313777
  (b) P(n) = −1280n² + 35520n − 185789, n = 0..30: 31 consecutive distinct primes in absolute value (17 negative), all ≡ 11
      (mod 40) as signed values, each with even period. Offered under the |P(n)| convention of Boston–Greenwood.

Puzzle 1135. Values ≡ 17 (mod 40) are ≡ 17 (mod 20), so the tens digit is odd and the last two digits have equal parity:
the digits of such a prime never alternate. Polynomial (a) therefore also gives 30 consecutive primes whose digits do not
alternate in parity. For comparison the Kazmenko–Trofimov cubic fails at n = 22 (70309 alternates), its longest stretch is
23; the Dress–Landreau quartic (3/4)x⁴+(1/2)x³−(4323/4)x²+(34415/2)x−62099 has a stretch of 27 (x = 6..32).

Verification (Python, sympy):
  from sympy import isprime, n_order
  P=lambda n:5*n**4-330*n**3+9395*n**2-130510*n+709337
  assert all(isprime(P(n)) and n_order(10,P(n))%2==0 and (P(n)//10)%2==1 for n in range(30))
  Q=lambda n:-1280*n*n+35520*n-185789
  assert all(isprime(abs(Q(n))) and n_order(10,abs(Q(n)))%2==0 for n in range(31)) and len({abs(Q(n)) for n in range(31)})==31

Puzzle 1209 (the listed 45 is invalid: 163, 613, 991, 1693, 1801 in it are lucky). P(n) = −3n² + 2799n + 22433 gives 34 consecutive distinct unlucky primes for n = 0..33: every value is ≡ 5 (mod 6),
which the second step of Ulam's lucky sieve removes, so unluckiness is automatic; the 34 values are prime (22433, 25229, …, 111533)
and P(−1), P(34) are composite. Note on the listed entry: Abs(36n²−810n+2753) does not give 45 unlucky primes: for n = 11, 13, 16, 17, 18 the values are negative
and their absolute values 1801, 1693, 991, 613, 163 are lucky numbers (A000959). 40 of the 45 are unlucky and the longest
consecutive unlucky stretch is 26 (n = 19..44). A longer consecutive unlucky run is already inside the Dress–Landreau
quartic (3/4)x⁴+(1/2)x³−(4323/4)x²+(34415/2)x−62099: x = −16..11 gives 28 consecutive distinct unlucky primes (x = 12 gives
5179, which is lucky).

Puzzle 1217. Let h = (p(n+1) − p(n))/2. With S the Dress–Landreau sextic x⁶/72 − 5x⁵/24 − 1493x⁴/72 + 1027x³/8 + 100471x²/18 −
11971x/6 − 57347 (prime in absolute value for x = −42..15), f(n) = |S(h − 43)| is prime for every n = 2..103519 (103,518
successive primes, 53 distinct), failing first at p(n) = 1349533 where the gap is 118. With Euler's shifted form,
g(n) = h² − 79h + 1601 is prime for every n = 2..1319944 (1,319,943 successive primes, 41 distinct), failing first at
p(n) = 20831323 (gap 210). Both verified by sieve to 2.2·10^7.

Puzzle 1190, k = 10. 9999999967, the largest 10-digit prime, is a Friedman number: ((9·9+9)/9)^(9+9/9) − 6·7 + 9.

Puzzle 1255 (proof of the conjecture). Let q = rev p, s = p + q. Since q < 10p, s < 11p = 11·sopfr(s), and s is even. An even s
with s < 11·sopfr(s) is k·P with P prime and k ∈ {2,4,6,8,10}, apart from 54 sporadic values all ≤ 876 (checked by hand/computer).
k = 2 gives q = p − 4, impossible as 9 | p − q; k = 6 gives q = 5(P−1), k = 10 gives P = p − 7 even; k = 4 gives q = 3p − 16 and
k = 8 gives q = 7p − 48, and a digit-by-digit analysis of rev p = 7p − 48 leaves only p = 10^n + 7, q = 7·10^n + 1, s = 8(10^n+1),
so P = 10^n + 1 must be prime, hence n = 2^k. 10^(2^k)+1 is prime for k = 0, 1 (p = 17, 107) and composite for k = 2..23, so the
complete list is {17, 107}, with any further solution requiring a prime of the form 10^(2^k)+1 with k ≥ 24.

Puzzle 1267, Q2. rev p is coprime to 2 and 3 (same digit sum) and to 11 (rev p ≡ ±p mod 11), and coprime to 5 exactly when the
leading digit of p is 1, 3, 7 or 9, which happens for 4/9 of the primes. Hence P(rev p prime) ≈ (4/9)·2·(3/2)·(5/4)·(11/10)/ln x =
(11/6)/ln x and the number of emirps below x is ≈ (11/6)·∫₂ˣ dt/ln²t; the ratio to x/ln²x tends to 11/6 ≈ 1.833, which is why the
observed 1.97 keeps falling. Against the published counts the prediction is within 1% from 10^7 to 10^14.

Puzzle 1099. The construction is unbounded: every block of ten values is an arithmetic progression of primes with difference
19# = 9699690, and the floor coefficients are determined by the block starting primes, of which 76 exist below 6·10^7.
With 57 blocks, H[n] = 35969 + 9699690n − 96801340⌊n/10⌋ − 9796⌊n/20⌋ − 22722⌊n/30⌋ + … (56 floor terms, coefficients attached)
gives 570 distinct primes for n = 0..569.

Puzzle 1097. f(n) = 9699690·(n mod 10) + Σ_{j=0}^{12} e_j·((⌊n/10⌋ + j) mod 13), e_j = [933516151, −104434997, 23700127,
−128911085, 56766199, 48442819, −1599797, −152799521, 32343931, −71698241, 45728731, 44720503, 43956415]/1014, is an integer
prime for n = 0..129, 130 distinct primes.

Puzzle 1080. σ₃(54608832726) = σ₃(56689652415) = σ₃(57381413815) = 190592992522906181161863557566464, obtained by multiplying the
known pair (184926, 194315) with the pair (291741, 295301) across coprime factors; the value has exactly these three preimages,
so a(3) ≤ 190592992522906181161863557566464.

Puzzle 931. S = 258 is minimal: S ≤ 257 forces every twin pair below (269, 271); all 8-pair sets with total ≤ 1028 (223 with distinct
primes, 466 reusing 5) were enumerated and none admits a 4×4 magic arrangement, while the S = 258 set does.

Puzzle 1028. f(n) = (35968n mod 35969) + (9481023n mod 94764426) + (204182n mod 4083624) + (1230n mod 36886) + (13256n mod 530202)
is prime and distinct for n = 1..49; the construction (block-linear in n with blocks that are prime arithmetic progressions of
difference 19#) extends to 129 and 199 distinct primes with 14 and 21 terms, so the record is unbounded under the stated rules.

Puzzle 1001, Q4. P = 391177608521960466267478281835624430526821956454882813 is prime with 2P − 1 a perfect square and 2P + 1
prime; its anti-divisor sum Q = 2159341913041376150843471723268350124352028933652894373 is prime and Q/P = 5.5201061257.
Reason: SAD(P) = σ(2P−1) + σ(2P+1) − 4P, so a square 2P − 1 = x² with x divisible by 3³·5²·7²·11·13·…·47 forces a large ratio.

Puzzle 1035. The equation τ(σ(x))·σ(τ(x)) = x has exactly the roots 1, 468, 3240: the unconditional Nicolas–Robin bound on τ and
Robin's bound on σ give τ(σ(x))·σ(τ(x)) < x for all x ≥ 127228, and a direct check below that (and to 3·10⁶) finds no other root.

Conjecture 81 (proof and the missing exponents). p^k ends with p exactly when k ≡ 1 (mod ord_{10^d}(p)), d the number of digits
of p (for p = 2: k ≡ 1 mod 4; p = 5: every k). p^k starts with p exactly when the fractional part of k·log10 p lies in
[log10 p − d + 1, log10(p+1) − d + 1), an interval of positive length. Since log10 p is irrational, k·log10 p is equidistributed
mod 1 along any arithmetic progression of k, so infinitely many k satisfy both: the conjecture holds for every prime (and for every
integer not divisible by 10 whose powers can end in it). Minimal exponents for the 21 primes marked ???: 233:138801, 263:768301,
353:108301, 367:109301, 373:193701, 397:46301, 409:41201, 421:78701, 431:62651, 433:57801, 457:1766101, 461:119701, 463:56801,
467:174201, 479:53651, 491:33751, 503:91201, 509:104351, 521:282076, 523:59401, 541:438501.

Conjecture 76 (unconditional proofs). Put x = p_n^(1/n), y = p_m^(1/m) > 1. From p_k < 2^k, p_K^(1/K) < 2 < x + y for every K, which
gives the "+" variants. From Ishikawa's p_{n+m} < p_n·p_m, p_{n+m}^(1/(n+m)) < (x^n y^m)^(1/(n+m)) ≤ max(x, y) ≤ min(xy, x + y − 1).
For n, m ≥ 2, Rosser's p_k < k(ln k + ln ln k) gives p_{nm} < p_n^m, hence p_{nm}^(1/(nm)) < x ≤ xy. So all six inequalities hold
for all n, m without Firoozbakht's hypothesis.

Puzzle 957 (probable primes, gmpy2 strong tests bases 2, 3, 5 and 30 Miller–Rabin rounds; ^ right-associative, unary minus
looser than ^, adjacent digits concatenated, as in the listed entries):
  (a) 1-2+3*(4*5^6)^(7*89)        2989 digits
  (b) -(1+2)+34^(5*6*7+890)       1685 digits
  (c) -9+8*7^(6*54*3^2)*1         2466 digits
  (d) -9+8*76^(54-3+2^10)         2023 digits

Puzzle 1201 (proof of optimality). Writing b = 6j, F(n) = G(n+2j) with G(k) = ceil(1.5k² + c*), c* = c − 6j² ≡ 3 (mod 6).
For a run of 26 successive n the residues mod 5, 7, 11 force c* ≡ 15 (mod 2310), and mod 13 no class survives: in every 13
consecutive even n one of F−2, F+2 and in every 13 consecutive odd n the value F is a multiple of 13. The only escape is the value
15 itself (13 and 17 are cousin primes), which forces c* = 15, i.e. exactly the listed family; it runs k = −25..25, so 51 successive
n and 26 distinct values, and neither can be exceeded. Other leading coefficients admit no class mod 5 or mod 7.

Puzzle 967, Q1. An exhaustive search over all 3^n assignments shows there is no expression ΠA − ΠB = ΠC using each of the first n
primes exactly once for 14 ≤ n ≤ 21. For n = 13 there are exactly five: Tramu's, and
  3·11·13·17·31 − 2·7·19·23 = 5·29·37·41,  5·29·37·41 − 2·3·7·13·17·23 = 11·19·31,  17·23·31·41 − 2·3·7·11·29·37 = 5·13·19,
  and 2·3·5·11·19·23 − 13·31·41 = 7·17·29·37.

Puzzle 1091. For every increment 6k with k ≤ 100 and every starting prime below 2·10^6, the longest stair is Cleary's 28 steps
(increment 12 from 31, i.e. 6n² + 6n + 31); with increment 6 the maximum is 21 (from 23); only increment 2 does better (Euler, 39).

Puzzle 1145, Q1. The listed a = 153479820268467961 comes from the period-360 covering set {5, 7, 11, 31, 73, 97, 151, 241, 631,
673, 1321, 23311} (orders of 4: 2, 3, 5, 5, 9, 24, 15, 12, 45, 24, 30, 45; every covering prime must satisfy (−6/p) = 1, since
k·2^(2m+1) + 1 = 6a²·4^m + 1), and it is the exact minimum over all 34,560 covers of that set and all sign choices of the CRT
roots. An exact-cover search over every period dividing 1440, with all admissible primes below 10^7 and all cyclotomic primes
below 10^13, finds no cheaper covering set; the next best is the same set with 54001 in place of 23311, giving
a = 2102924150668420411 (k·2^80 + 1 prime, so k is not Sierpiński). So no smaller a exists within those bounds.

Puzzle 808. 108864424468801 is a palindromic prime that is palindromic in 227 bases between 2 and p−2 (221 of the form [1,c,1],
5 of the form [a,c,a], and base 10); p − 1 = 2^6·3²·5²·7·11·13·37·43·47·101. Counting convention identical to the listed 82.
Puzzle 830. K = 2012: N = 35757277839360 = 3520·21·4·2^11·3^10; K = 2013: N = 174142586880 = 60·54·2^13·3^8 (both smaller than
listed; an exhaustive prime-directed search confirms the listed values for K = 2014–2017 and these two as minimal).
Puzzle 905. With a_i = 224584605939537911 + i·81292139·223092870 (the AP-27), P(x) = x + d + 18·Π_{i=0}^{25}(x − a_i) and
f(0) = a_0 gives 28 primes in a row, f(27) being a 451-digit probable prime.
Puzzle 908, Q2. p = 68516818704324257201795329467591133865835633315118443095966860117, q = p² − p + 199 (127 digits, prime):
the residue chain is 199, 197, 193, 191, 181, 179, 173, 167, 163, 157, 149, 137, 127, 113, 109, 107, 101, 97, 89, 83, 71, 67, 61,
53, 43, 41, 37, 31, 23, 17, 11, 5, 2, 1 (34 terms).
Puzzle 890, Q1. No 3×3 magic square consists of three primitive Pythagorean triples (parity of the Lucas form forces the even
legs to be c−b, c, c+b and the hypotenuses into an arithmetic progression; the resulting quadrics have only the degenerate b = 0).

Puzzle 793 (smallest prime with K distinct digits, every pair adjacent somewhere). Smaller than listed, same length:
  K = 6:  1012031234062461463
  K = 8:  10203123405142534560716273657467
  K = 10: 101203123405142534560716273647567809182938495869789
All prime, all pairs adjacent. Minimality not proven (search cap hit on some digit sets).
Puzzle 790. Both listed n = 16 values are minimal: the digit sum forces n ≡ 1 (mod 3), so with Langford's n ≡ 0, 3 (mod 4)
only n = 4, 7, 16, … qualify; n = 4 and n = 7 give no prime, and an exhaustive enumeration below the listed n = 16 values finds
no smaller prime or emirp.

Puzzle 597, Q2. f(x) = x² − 9999x + 25242757 = (x−5000)² + (x−5000) + 247757 takes a prime or semiprime value for 9743 of the
x = 0..10000 (listed: 9567 for x² + x + 247757). Re-centring the listed polynomial on the middle of the range shrinks the values
by a factor of four, which raises the share of primes and semiprimes.

Puzzle 607. p = 10^1888529 − 10^944264 − 1 is a proven prime (the largest known palindromic prime, Propper and Batalov 2021,
Prime Pages). Because p is sparse, its powers consist of separated binomial-coefficient blocks inside runs of 9s and 0s, so whole
digits never occur: p² (3,777,058 digits) has no 3, 4, 5, 6; p³ (5,665,587 digits) has no 1, 4, 8; p⁷ (13,219,703 digits) has no 6.
Listed: a 7022-digit sixth power with no digit 2.

Puzzle 677 (reduction). For odd primes p + q = k² forces p ≡ −q (mod 4), and 2 + q = k² forces q ≡ 7 (mod 8), so the graph is
bipartite with parts A = {2} ∪ {p ≡ 1 mod 4} and B = {p ≡ 3 mod 4}. A Hamiltonian path needs |A| − |B| ∈ {−1, 0, 1} and a cycle
needs |A| = |B|; Chebyshev's bias keeps |A| − |B| negative except in short windows. At the tried values P = 238373 and 409271,
|A| − |B| = −51 and −66, so no path can exist there. Combined with the degree conditions, the smallest P for a path lies in
[615721, 634187] or is at least 12305677, and no cycle exists for P < 12305753.

Puzzle 631. Yes: by Shiu (Strings of congruent primes, J. London Math. Soc. 2000) there are, for every q, four consecutive primes
all ≡ 1 (mod q); their three gaps are positive multiples of q, hence all ≥ q. Example q = 30: 4560121, 4560151, 4560181, 4560211.

Puzzle 712. n = 33 is the maximum. The n pair sums are distinct, lie in [3, 4n−1], are odd primes or even squares, the number of
even sums is even, their total is exactly n(2n+1), and the c largest sums total at most c(4n−2c+1). A subset-sum check over the
admissible values shows these conditions are satisfiable for n ≤ 33 and not for 34 ≤ n ≤ 50; for 51 ≤ n ≤ 10^4 there are too
few admissible values to reach n(2n+1), and beyond 10^4 Rosser's bound on π(x) leaves fewer than n values. The same bound shows
Kamenetsky's variants (46 with cubes, 50 with all perfect powers) are optimal.

Puzzle 685, Q3. Yes for every N ≥ 14: if a solution for N ends in N, append N+1, …, N+30 in a fixed order depending on N mod 15
so that every new adjacent sum 2N + a + b is odd and divisible by 3 or 5; with explicit base solutions ending in N for
N = 15..44 (and the known N = 14) this gives an induction in steps of 30. Checked directly for all N up to 3000.

Puzzle 725. Vantieghem's 2^75·3^40·5^96 is the smallest number with five representations a·b^a (a = 1, 2, 3, 5, 8), not only
among numbers of the form 2^a·p^b·q^c: N = a·b^a forces every exponent e_p ≡ v_p(a) (mod a), so the minimum for a set of
a-values is a per-prime congruence problem, b ≥ 2 bounds a ≤ 362, and the optimum over all 4-sets of a-values is {2, 3, 5, 8}.

Puzzle 720 (partial). No solution exists when the second square has an even number of digits.

Puzzle 522. k = 15 (divisors 2..47), the page's best being k = 14 (Schneider): the 15 consecutive primes starting at 3355845769
and the 15 starting at 5130974053 satisfy p_i | x_i + y_i for i = 1..15; this pair has the smallest sum of starts (exhaustive below
2·10^10, via exact residue keys of all 15-prime runs matched against negated keys). Six further pairs: 1978800407/7379421781,
3518687563/11898022561, 10679573911/12240324973, 6227201249/17034376213, 4986216821/19768069171, 9522197759/18828631421. No k = 16
below 2·10^10. (Our k = 14 pair 171145951/892667701 is Schneider's listed one; a second k = 14 pair is 572423497/604335019.)

Puzzle 516, Q1. 59 is the only n > 1 with n = P + π(P), P the product of the digits: for a d-digit n with leading digit a,
n ≥ a·10^(d−1) while P + π(P) < 2P ≤ 2a·9^(d−1), so 10^(d−1) < 2·9^(d−1), forcing d ≤ 7; a direct check below 10^7 gives only 59.

Puzzle 476, Q1. 30 consecutive odd Collatz terms all prime (probable primes, BPSW): the trajectory of the 458-digit seed
20881218029883114087462037684915949459852083859305980179599891154852667240244280971846000618939595652174616853717131447047893480373069391511926667892814380652372539592884032796095400478474975738595027620424891514872997849733467866845811382115562083569535631230897200316429831520955622044654612713065967871612363314866544794577516806790471965226955873578286918183119563212872182659578919790764381240479159809555290525309714801805393064565377051172515958052181
has 30 odd terms down to 5, all prime. Built backwards from 711868714549 with q = (p·2^k − 1)/3, keeping the smallest prime
predecessors at each level (as suggested on the page by J. K. Andersen).

Puzzle 450. The twin primes 2996863034895·2^1290000 ± 1 (PrimeGrid 2016, proven) are consecutive, and their sum
2^1290001·3²·5·18583·3583757 has 1290006 prime factors counted with multiplicity (listed: 195005).

Puzzles 398 and 438. N = A·10^900 + 1 (1057 digits) with
A = 1057447767801982899810936078986870322855097083184870799512294142679453394807877910422539690997221686644824565309308629748242833059104863529225434120688108130
is prime (Pocklington, N − 1 = A·10^900, witness 3) and every one of its 10560 interior digit insertions is composite. A was chosen
by the Chinese remainder theorem so that 31 primes with ord_10(p) | 240 cover most insertion positions in the zero run.

Puzzle 435. m = 60493590969525342720 = 2^9·3^5·5·7^3·13^2·31^2·41·42577 satisfies φ(m) + σ(m) = 5m.
Puzzle 458. n = 678395112906914180368298499070649370 (Pebody's example from 451 times 47³) has P(σ(n)) ⊂ P(n) ⊂ P(φ(n)).
Puzzle 493. Yes for every odd prime p and every x + y = p: writing (√x + i√y)^p = A√x + iB√y gives p^p = xA² + yB² with
gcd(A, B) = 1 and A ≠ B (e.g. 5^5 = 41² + 4·19²).
Puzzle 490. Beyond n = 5, 7, 15 no odd n gives a square 2^n − 2^k + 1 (k ≥ 4 by Beukers' bound on x² + D = 2^n, k = 3 is
Ramanujan–Nagell); k = 3 is forced.

Puzzle 227 (RP 1.75, chain of primes floor(t^j)). t = a/2^2760 with a the 835-digit integer in h0227_best_3001.txt (floor(t) = 3001):
floor(t^j) is prime for every j = 1..239 (probable primes; listed best 100, D. Terr). Built by nested intervals: at step k choose a
prime inside [lo^k, hi^k), backtracking when none exists; with t near 3000 the expected number of choices per step stays above 1
far beyond 100.

Puzzle 249, Q2. A 3×3 magic square of 12-digit pandigital primes with pandigital magic sum 961547036829 (listed 1530758629047):
  320515674389  320518683497  320512678943
  320512683497  320515678943  320518674389
  320518678943  320512674389  320515683497
Each entry is a 6-digit high block over one 5-digit set and a 6-digit low block over the complementary set, so pandigitality is
automatic; the high and low blocks each run through a 3-term arithmetic progression. All entries proven prime.

Puzzle 307 (Costello's P·Q·10^M Smith scheme). N = 7·(2^136279841 − 1)·10^2192 is a Smith number with 41,026,513 digits:
S(7·M52) = 184611070 = 7 + S(M52) + 7·2192 with S(M52) = 184595719 (listed: Soule's 127·M42·10^M, about 7.8M digits). Note that
the listed Soule number needs M = 662, not 4634. Yates scheme, larger still: 9·R86453·Q^28419·10^6317743999 with the proven palprime
Q = 10^390636 + 999·10^195317 + 1 (17,419,314,937 digits; Smith by the block-coefficient digit-sum identity, relies on R86453 being
prime, ECPP Enge 2023).
Puzzle 299. The smallest start of an increasing run of 9 is 35014031359 (= 68386780·2^9 − 1), the run being
p_{k+1} = (3p_k + 1)/2: 35014031359, 52521047039, …, 897371327159. Every such run has the form m·3^k·2^(9−k) − 1, and a complete
sieve over m below 68386780 finds none smaller; no run of 10 starts below 1.64·10^13.

Puzzle 324, Q3. 99989897979696968585858484848473737373737373626262626262515140405151404051 is a 74-digit self-descriptive
prime (probable prime; each pair cd says digit d occurs c times), obtained by reordering the digit pairs of Ash Manning's maximal
74-digit self-descriptive number. Listed: 70 digits.
Puzzle 340, Q1. p = ceil(10^3923·(1 + √22001)/2) is a 3925-digit probable prime and p² = "55" followed by p followed by a block
below 10^3923, so p appears inside p². Listed: 1339 digits.
Puzzle 356. Sidon sets of primes with smaller maxima: K = 20: max 661 {2,3,5,29,79,97,107,193,239,311,349,401,461,541,577,599,607,
641,647,661}; K = 25: max 1297; K = 30: max 2213 (sets in the attached notes). Listed: 751, 1409, 2273.
Puzzle 359, Q1. The first 202 primes in a circle with neighbours and opposite pairs sharing no digit (listed: 108); 202 is the
maximum by Clark's argument that no such cycle exists beyond 202.
Puzzle 342, Q3. Opposite faces (4, 64), (36, 144), (49, 361): eight distinct prime vertex sums 89, 149, 197, 257, 401, 461, 509, 569,
total 658, minimal by exhaustive search over bases up to 36 (listed: 1330). With 0 allowed as a square: 286.
Puzzle 373, Q3. 2^82589933 − 1 is a self number (no n with n + digitsum(n) equal to it), the largest known self prime; every larger
known Mersenne prime is not self. Listed: 2^24036583 − 1.
Puzzle 325, Q4. A Zeisel number with 10008 digits: p₁ = 12487, p₂ = (10^21 + 1245)·7723# + 1 (3336 digits, proven by Pocklington),
p₃ = A·p₂ + B with A = (p₂ − 1)/12486 − 1, B = 12487 − A (6668 digits, probable prime).
Puzzle 353. Grids of the first n² primes exist for n = 12 and n = 13 (attached); with n = 6–8 and n ≥ 15 impossible, only n = 9 is open.

Puzzle 65 (multigrade relations in consecutive primes). Degree 5 with 12 consecutive primes (listed: degree 3, Stinchcombe 2021):
with c = 19765897565467, A = c + 2·{0, 8, 11, 27, 30, 38} and B = c + 2·{2, 3, 18, 20, 35, 36} are the 12 consecutive primes
19765897565467 … 19765897565543 and Σa^k = Σb^k for k = 1..5. Built from the ideal Prouhet–Tarry–Escott solution
[0,8,11,27,30,38] = [2,3,18,20,35,36], whose doubled offsets form an admissible prime pattern. Degree 4 (open beyond 1.6·10^9):
c = 835589088973, A = c + 2·{0,18,23,57,59}, B = c + 2·{3,9,32,50,63}, 10 consecutive primes. All proven prime.
Puzzle 60 (page corrections): 3240034841 is a chain of the second kind, and 378903601 is not prime (should read 378903061).

Puzzle 87. Q1: A = [[53,251,197],[311,167,23],[137,83,281]], B = [[257,11,269],[191,179,167],[89,347,101]] give A + B + 1 a prime magic
square with sum 1041 (listed 1263), minimal over all 3×3 prime magic squares with entries below 2000. Q2: A = [[41,113,59],[89,71,53],
[83,29,101]], B = [[29,167,71],[131,89,47],[107,11,149]], C = [[67,79,163],[199,103,7],[43,127,139]] give A + B + C prime magic with
constant 789 (listed 3327), minimal by the same check. Q3 (4×4, unpublished): A + B + 1 with constant 548 and A + B + C with constant
570 (matrices in notes).
Puzzle 92. n = 5 pile of prime spheres with top 4999 and total 16561 (listed: top 804313, total 2675763); first piles for n = 6
(top 23911, total 80076) and n = 7 (top 135433, total 457468); bottom rows in notes.
Puzzle 99. p = 10^3000 + 10^1889 + 10^1500 + 10^1111 + 1 (3001 digits, probable prime) is a palindrome whose square has no carries,
so R(p) = p and p² = R(R(p)²) (listed: 50 digits).
Puzzle 81 c). Least magic squares of primes p with 2p+1 and 4p+3 also prime magic: magic sum 145060413; with 2p−1, 4p−3: 143168367
(squares in notes; minimal by exhaustive search over centres below 4.8·10^7).
Puzzle 106. Four 3×3 prime magic squares summing to the constant 2000 matrix (k must be even, k = 2 is impossible, so 4 is least);
maximum k = 26; for 2001, k = 3 exists and the maximum is 27.
Puzzle 75, Q2. The smallest palindromic prime with digit sum 2000 has 223 digits: 10^223 − 1 − (10^221 + 10^220 + 10^124 + 10^111 +
10^98 + 10^2 + 10) (probable prime); claims 1, 2 and 4 are empty since every 2000-digit palindrome is divisible by 11.

Puzzle 134, Q3. A 201-digit carrousel prime decade with one active digit: 10·B + 1, 3, 7, 9 are all probable primes, where B (200 digits,
only the inactive digits 0, 2, 4, 5, 6, 8) is
28266822285522252262205200548226688846285220488406648065224005542545688222462886502204488505285626565285254522005586452866085484025260620884668502226056465885558042646664604085455288052024585686255804
(listed: 50 digits, M. Bell). Q4: a 100-digit carrousel prime with exactly one inactive digit (in notes).
Puzzle 170, Q10. No prime n has n + 1 a base-2 pseudoprime: an even psp(2) N = 2m (m odd, m > 1) has ord_m(2) = t with
1 < t < N − 1 and t | N − 1, so N − 1 is composite.
Puzzle 172, Q1. K = 9: minimal L = 113 (13 ones, 488 sequences), e.g. 1.1.1.1.1.1.1.3.19.17.7.23.2.13.5.11.1.1.1.1.1.1;
K = 10: minimal L = 144 (15 ones).
Puzzle 179, Q1. French: TROIS + ONZE = SEPT + SEPT, 12689 + 6053 = 9371 + 9371, all prime; also CINQ+CINQ+ONZE = SEPT+SEPT+SEPT,
2879·2 + 6701 = 4153·3.
Puzzle 189, Task 2. Every n ≤ 120 settled: paths found for n = 52, 53, 56, 58, 67–70, 72, 80, 82, 83, 85, 86, 97; none for 44–47, 49,
51, 54, 57; so the threshold is n₀ = 57.

Puzzle 639. For every m there is a composite solution of σ(n) + 12m = σ(n+12m) as soon as P, P+2, P+6m, P+6m+2 are all prime:
n = P(P+6m+2), n+12m = (P+2)(P+6m), and σ(n+12m) − σ(n) = (P+3)(P+6m+1) − (P+1)(P+6m+3) = 12m. The pattern {0, 2, 6m, 6m+2} is
admissible for every m (which explains the 12), so the claim follows from the prime-quadruple (Hardy–Littlewood) conjecture;
such a P exists for every m ≤ 3.3·10^7 (largest P = 135281 at m = 27978486). Gives 65, 95, 341, 155, 473 for m = 1..5 (the least solutions overall are 65, 80, 125, 63, 99, mostly of other shapes).
Puzzle 720. Via Fatou–Grace, a solution N/a must be a convergent of √(10^k+1) or one of its two neighbouring fractions; checking
those for every k ≤ 2400 (and the even-k impossibility) leaves only 49 and 169.
Puzzle 434. A prime solution other than a Mersenne prime exists exactly when an almost perfect number 2u² (u not a power of 2) has
2u² − 1 prime, so the question contains the open almost-perfect problem; only Mersenne primes for x ≤ 4·10^7.

Puzzle 1230, companion (odd period). P(x) = 5560x² − 181080x + 1591351 gives 26 consecutive distinct positive primes for x = 0..25,
all ≡ 31 (mod 40), so p ≡ 3 (mod 4) with (10/p) = +1 and the period of 1/p is odd for every one (verified with ord_p(10)).
Values: 1591351 1415831 1251431 1098151 955991 824951 705031 596231 498551 411991 336551 272231 219031 176951 145991 126151 117431
119831 133351 157991 193751 240631 298631 367751 447991 539351. No 27-run among quadratics with |Q| ≤ 5·10^4 in any odd-period class.

Puzzle 77. First prime pine with R = 10 rows (each entry the average of the two below it; open since 2012). Bottom row
3548161 12418561 54405121 351859201 368417281 3437575681 8200980481 18681062401 47753502721 809036659201, apex 6076960891;
all 55 entries distinct primes ending in 1 (so also a one-colour pine for Q3), sum 2010610336405. Construction: odd integer entries
force the bottom row to agree mod 2^9; taking every bottom entry ≡ 1 (mod 1155·2^9) makes every entry ≡ 1 mod 3·5·7·11·13, which
removes the small-prime obstruction that stopped earlier attempts at the last diagonal. Not claimed least.
Puzzle 353, n = 9: impossible. Among the first 81 primes exactly 14 contain both digits 1 and 3 and exactly 16 contain neither; a
"both" cell may only touch "neither" cells, the 14 "both" cells are pairwise non-adjacent, and any 14 pairwise non-adjacent cells of
a 9×9 grid have at least 18 distinct neighbours (exhaustive), more than the 16 available. With n = 6–8 and n ≥ 15 already impossible,
the problem is now settled for every n.
Puzzle 333: the record 85 stands; it is the unique 85 (up to symmetry) among all magic-sum-23 squares with at most 6 even/5 cells.

Puzzle 553. The product of the 333 consecutive primes 523, 541, …, 3001 equals the sum of all integers from p to q, where p and
q = p + 2592 are consecutive primes (1060 digits, probable primes; every integer strictly between them fails Miller–Rabin, so they are
consecutive). Listed record: 319 (Resta). Structure behind all solutions: with window [a, L] and k = q − p, k + 1 must be a squarefree
product of window primes, k/2 must avoid window primes, and every other window prime divides p + k/2; here k + 1 = 2593 is prime and
k/2 = 2^4·3^4. Full p in the attached file. Page typos: Resta's "239" should be 229; van Delden's p = 10131542901 should be
10131543901, and his 18-term window starts at 277.
Puzzle 225. 657 (A = 247757) is the maximum for every A ≤ 4.6·10^7 (exhaustive), and the Hardy–Littlewood constant shows no larger A
can compete.


Puzzle 1190 note: the page's best is 9999999001 (Stinchcombe, 2024); 9999999967 is larger and is the largest 10-digit prime.
Puzzle 1255 note: Volpatti claims the family classification without a posted proof; the proof above is the missing one, and the
page states GF_k composite for 2 ≤ k ≤ 30.
Puzzle 353 note: Schneider's n = 9 remark assumes a checkerboard placement; the neighbour-count argument above makes it rigorous.

Puzzle 1072, k = 4 (reduction). A run must be {3^a−4, 3^a−2, 3^a, 3^a+2} (a odd) or {3^a−2, 3^a, 3^a+2, 3^a+4}. Even a ≥ 4 kills
3^a−4 = (3^(a/2)−2)(3^(a/2)+2); a ≡ 0 (mod 4) kills 3^a+4 = x⁴+4 = (x²+2x+2)(x²−2x+2); odd a ≥ 5 forces 3^x − 5^y = 2 or
5^y − 3^x = 2, whose only solutions are small (congruences mod 125, 11, 101, 20); a ≡ 2 (mod 12) forces 3^x − 7^y = 2 (only small
solutions, mod 42 and 43). Only a ≡ 6, 10 (mod 12) remain, none below 9000, and no covering set can close them.
Puzzle 1096. Under the page's 37/73 pattern (T(n) − σ(n) and T(n) + σ(n) reversals of each other, both prime) there is no solution
other than n = 10 for n ≤ 4.47·10^14: rev(a) − a = 2σ(n) restricts σ(n) to a short explicit list per digit length (333 values for 28
digits), and every n with σ(n) in the list was enumerated.
Puzzle 437. No covering system can make S_p = {2^(p+1) − 1 − 2^k} all composite along a progression of p: if ord_q(2) divides
p+1−k then N_k ≡ −1 (mod q), so for any finite prime set with lcm of orders L ≤ p the indices k ≡ p+1 (mod L) escape every prime.

Puzzle 1022. New law: if q = 2n − 1 is prime and q ≡ 1 or 3 (mod 8), then q divides (n − 1)^n + n (Euler's criterion:
2^n·x ≡ (−1)^n + (2/q) mod q). Obstruction: if a prime q divides n(n − 1) then x(n) ≡ ±1 (mod q), so every n ≡ 1 (mod ∏Q) escapes
any finite prime set Q; no fixed-prime covering can prove the conjecture, and a heuristic predicts a prime value eventually.
Puzzle 672. Every solution is odd with σ(x)/x < 3/2; x = 3^e solves it exactly when σ(3^e) is prime; non-square x need σ(x) = s² or
2s². No solutions besides 9, 729, 531441 for x < 7·10^9, non-square x < 4.2·10^13, square x < 10^16.
Puzzle 1072, k = 4 (complete reduction). 9^b + 2 and 9^b + 4 are never perfect powers (Z[√−2] and Z[i] arguments); 9^b − 2 for odd b
is not a perfect power for exponents up to 1499 by congruence sieves (and beyond, by Katz–Pratt's 2025 preprint on x² − 2 = y^p). Hence
the remaining class has a k = 4 run exactly when 9^b − 2, 9^b + 2, 9^b + 4 are all prime (an admissible {0, 4, 6} pattern); none for
b ≤ 1500.

Puzzle 333. 85 is the maximum: a branch-and-bound over every 5×5 digit magic square of every magic sum 0–45 (bounding each unfinished
line by the most primes any completion with that sum can hold) finds no square with 86 or more distinct primes, and exactly 8 with
85, the symmetry images of Gupta's 19733/61493/71537/63671/39119. The same code gives 46 for 4×4 with exactly Gupta's two squares.
Puzzle 72. No palprime of 25 digits gives 9/10 or 10/10 (exhaustive over all 4·10^12 candidates with first digit 1, 3, 7, 9; lengths
20–24 and 26–30 are excluded since 8/10 or better needs L ≡ 1 mod 6), so the smallest 9/10 has at least 31 digits (listed bound 25).
A second 8/10 palprime of 19 digits: 7808765306035678087 (primes for d = 0,1,2,3,5,6,7,9). Heuristic: first 9/10 expected at 31
digits, first 10/10 near 37.

Puzzle 419, Q4. P = 47 (best on the page and in Wroblewski's linked directory: P = 31): N = product of 336 distinct primes q_i, each
q_i + 1 7-smooth, with SOPF = Σq_i = 3^42·5^25 = 32609399894330608609020709991455078125 and σ(N) = (SOPF·2^336)^47 exactly. Also
P = 32, 36, 40, 44 (files attached). Method: write q_i + 1 = 2^a·3^b·5^c, so the conditions become Σa = Pk, Σb = Px, Σc = Py, Σq = S;
a steered greedy descent through primes of geometrically decreasing size tracks the exponent budgets, and an exact pruned search
finishes the small primes.
Puzzle 1251, Q3. (a, b) = (1, 518918399), b + 1 = 2^8·3^4·5^2·7·11·13: 477 distinct cycles of p ↦ GPD(p + b), all elements below 10^9
(best on page: 72, Gusev). Mechanism: for a cyclic factorisation b + 1 = s_1···s_k, p_i = 1 + s_i + s_i s_{i+1} + … satisfies
p_i + b = s_i·p_{i+1}, so a highly divisible b + 1 with many prime p_i gives many cycles.
Puzzle 413. Equivalent to a rational Büchi-type sequence (y0 + ir)² − 4n square for 6 consecutive i with one-signed y; no length 6 up to
primitive height 6000 or among 23-smooth n ≤ 10^11 with ≥ 400 divisors; six new smallest length-5 classes: 6806800, 452895300,
3330402075, 8171200800, 11023412400, 51677425800.

Puzzle 1204 (explanation of the 51.6%). 30030 = 13#, so for a prime p < 15015 the number 30030 − p is automatically coprime to
2, 3, 5, 7, 11 and 13. By the Hardy–Littlewood heuristic this raises the chance that 30030 − p is prime by the factor
∏_{q | 15015} (q − 1)/(q − 2) = 3.879 (5.121 with the twin-prime constant 2C₂) compared with a random number of the same size, which explains why 905 of the 1755 primes below
15015 (51.6%) have 30030 − p prime. The same count for other half-primorials: n = 15: 50.0%, 105: 70.4%, 1155: 59.7%,
15015: 51.6%, 45045: 45.6%, 255255 (= 17#/2): 42.3%. The extra factor grows only like log log n while the prime density falls like
1/log n, so 15015 is the last half-primorial above 50%, and no larger one should exceed it (heuristic plus check, not a proof).
