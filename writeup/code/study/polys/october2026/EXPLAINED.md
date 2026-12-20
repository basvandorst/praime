# How each record was beaten, in plain English

Each entry: what the puzzle asks, the best on the page, what pointed us to the idea, and why the idea works.

## Turning a side condition into a remainder rule

**1230: primes in a row whose 1/p repeats with an even block.** Page best 29.
- Idea came from: the condition "even block length" sounded like it depended only on the prime's remainder. It does: if 10 is a non-square modulo p, the block length must be even.
- Why it works: every prime with remainder 7, 11, 17, 19, 21, 23, 29 or 33 when divided by 40 has that property. A formula whose outputs all share one of those remainders gets the "even block" for free. Only primality is left to find. Result 30 (31 counting negative values).

**1135: primes in a row whose digits never alternate odd/even.** Page best 23.
- Idea came from: looking at the 1230 polynomial's outputs, all ending in 17, 57, 97 … with an odd tens digit.
- Why it works: remainder 17 mod 40 forces the last two digits to be odd-odd, so the digits can never alternate. The same polynomial answers both puzzles. Result 30.

**1209: primes in a row that are all "unlucky".** Page claimed 45, really 26.
- Idea came from: the lucky-number sieve's second step crosses out every number that leaves remainder 5 mod 6.
- Why it works: a formula whose outputs all leave remainder 5 mod 6 can only produce unlucky primes. We checked the page's 45 against the sieve and found 5 lucky numbers in it. Result 34.

**1230 companion: odd block length.** Not asked on the page.
- Why it works: remainder 31 mod 40 forces an odd block length in the same way. Result 26.

## Re-using objects that already exist

**1217: f(p(n+1), p(n)) prime for many n in a row.** Page best 30,800 n.
- Idea came from: gaps between consecutive primes stay small for a very long time.
- Why it works: feed half the gap into a record prime-generating polynomial. That polynomial is prime for every small input, so the output stays prime until a gap too large for it appears, which takes over a million primes. Result 103,518 n (53 distinct), or 1,319,943 n with Euler's polynomial.

**1190: largest 10-digit Friedman prime.** Page best 9999999001.
- Idea came from: asking whether the largest 10-digit prime, 9999999967, could itself be written from its own digits.
- Why it works: ((9·9+9)/9)^(9+9/9) − 6·7 + 9 equals it, using each digit once. No larger answer can exist.

**607: largest prime power that never uses some digit.** Page best 7022 digits.
- Idea came from: a prime that is almost all 9s has powers made of a few short blocks separated by long runs of 9s and 0s.
- Why it works: the record palindromic prime 10^1888529 − 10^944264 − 1 is proven prime, and its 7th power (13.2 million digits) never contains a 6.

**450: sum of two consecutive primes with the most prime factors.** Page best 195,005.
- Idea came from: the sum of twin primes k·2^n ± 1 is 2^(n+1)·k, which is almost all factors of 2.
- Why it works: PrimeGrid's proven twin primes 2996863034895·2^1290000 ± 1 give a sum with 1,290,006 prime factors.

**373: largest self prime.** Page best 2^24036583 − 1.
- Why it works: a known test for "self numbers" applied to the newer Mersenne primes shows 2^82589933 − 1 is one.

**905: primes in a row from a recursive formula.** Page best 19.
- Idea came from: the rules only forbid the formula x + d.
- Why it works: a polynomial that passes exactly through the 27 numbers of the record prime arithmetic progression reproduces them one after another, and its next output happens to be prime too. Result 28.

**65: equal power sums using consecutive primes.** Page best degree 3.
- Idea came from: integer sets with equal sums of 1st to 5th powers are known (Prouhet–Tarry–Escott solutions).
- Why it works: doubling such a set gives an offset pattern that primes can fill. We then looked for 12 consecutive primes with exactly that spacing. Result degree 5.

## Building blocks that make the count unlimited

**1099: floor-function formula giving distinct primes.** Page best 120.
- Idea came from: taking the record formula apart showed it was 12 blocks of 10, each block an arithmetic progression of primes.
- Why it works: there are many such progressions with difference 19#, and each adds 10 more primes, so the formula can be made as long as you like. Result 570.

**1097: the same with "mod" instead of floor.** Page best 65.
- Why it works: the same blocks can be switched on and off using mod. Result 130.

**1028: sums of (A·n mod B).** Page best 41.
- Why it works: (A·n mod (A+1)) behaves like a constant minus n, and a well-chosen modulus behaves like a floor, so the 1099 blocks carry over. Result 49 with five terms.

## Constructions using divisibility

**1080: smallest number with three solutions of σ₃(x) = y.** Page had none.
- Idea came from: σ₃ (the sum of cubes of divisors) multiplies when the factors share no prime.
- Why it works: two known coincidences, multiplied across coprime factors, give three numbers with the same σ₃.

**1001: anti-divisor ratio.** Page best 4.78.
- Idea came from: the anti-divisor sum of a prime is σ(2P−1) + σ(2P+1) − 4P, and an odd result forces 2P − 1 to be a square.
- Why it works: choose that square root with many small factors, so its divisor sum is huge. Result 5.52.

**808: a palindromic prime that is a palindrome in many bases.** Page best 82.
- Idea came from: a 3-digit palindrome [1, c, 1] in base b happens exactly when b divides p − 1.
- Why it works: make p − 1 divisible by many small numbers and p has hundreds of such bases. Result 227.

**553: a product of consecutive primes equal to the sum p + … + q of consecutive primes.** Page best 319.
- Idea came from: all 18 earlier solutions share one rule. The gap k = q − p must make k + 1 a product of primes from the run, with no run prime dividing k/2.
- Why it works: the rule turns a blind search into a ranked list. Our model reproduced the old solutions first, then pointed at the run starting at 523. Result 333.

**1251: most cycles of "add b, keep the largest prime factor".** Page best 72.
- Idea came from: analysing the record b. Every way of splitting b + 1 into factors in a circle builds an explicit cycle.
- Why it works: choose b + 1 with lots of small factors. Result 477.

**419: σ(N) a power of the sum of N's primes.** Page best P = 31 (in Wroblewski's linked files).
- Idea came from: his solution's primes shrink by a steady factor, about a fifth of what is left each step.
- Why it works: track how many factors of 2, 3 and 5 are still needed and descend greedily. Result P = 47.

**830: smallest N with ∏(aᵢ+1) = K·∏aᵢ.** Page best for K = 2012 and 2013.
- Why it works: the largest prime still needed forces the next factor, so the search follows a short forced path. Result 13.6× smaller for 2012, 2.2× smaller for 2013.

## Choosing where to search

**957: largest primes written with the digits 1..9 (or 0..9) in order.** Page best 489–753 digits.
- Idea came from: the earlier solver stopped near 700 digits for no structural reason.
- Why it works: at 2,000–3,000 digits there are enough possible expressions per prime to expect hits, and testing is still fast. Result 1,685–2,989 digits.

**597: most prime-or-semiprime values of a quadratic on x = 0..10000.** Page best 9567.
- Idea came from: the values near x = 10000 are 16 times larger than near x = 0, and large numbers are less often prime.
- Why it works: shifting the same polynomial so its middle sits at x = 5000 makes all values about four times smaller. Result 9743.

**227: floor(tʲ) prime for j = 1, 2, 3, ….** Page best 100.
- Idea came from: each new prime only narrows the range t may lie in.
- Why it works: pick a prime at each step, back up when no prime fits. With t near 3000 there are enough choices to keep going. Result 239.

**476: odd Collatz terms all prime.** Page best 19.
- Idea came from: a suggestion already on the page, to build the chain backwards.
- Why it works: from a prime, the possible predecessors are (p·2^k − 1)/3. We kept the smallest prime ones at each level. Result 30.

**522: two runs of consecutive primes, the i-th prime dividing x_i + y_i.** Page best k = 14.
- Idea came from: matching runs is a key lookup, not a pair-by-pair comparison.
- Why it works: give each run a key from its remainders. Matching keys are found by sorting, which made 2·10^10 reachable. Result k = 15.

## Number shapes that satisfy the rule automatically

**99: p² = reverse(reverse(p)²).** Page best 50 digits.
- Why it works: a palindrome whose square has no carries reverses to itself, so the rule holds automatically. Only primality had to be checked. Result 3001 digits.

**340: a prime that appears inside its own square.** Page best 1339 digits.
- Why it works: p ≈ 10^g·(1+√K)/2 makes p² start with a few fixed digits followed by p itself. Result 3925 digits.

**324: largest self-descriptive prime.** Page best 70 digits.
- Why it works: reordering the digit pairs of the known maximal 74-digit self-descriptive number keeps the self-description, and one ordering is prime.

**398 / 438: a prime that no digit insertion keeps prime.** Page best 1000 digits.
- Why it works: choose the number so that small primes divide most insertion positions, then check the rest. Its form A·10^m + 1 lets the prime be proven with a short certificate. Result 1057 digits, proven.

**908: a long chain of descending prime remainders.** Page best 14.
- Why it works: q = p² − p + 199 forces the first remainder to be 199. Each further step is a condition we solved with the Chinese remainder theorem. Result 34.

**307: largest Smith number.** Page best 7.8 million digits (Costello's method).
- Why it works: 7 × (52nd Mersenne prime) × 10²¹⁹² balances the digit sums exactly. Result 41 million digits.

**249: magic square of pandigital primes.** Page best sum 1530758629047.
- Why it works: give each entry a 6-digit top half from one set of five digits and a bottom half from the other five, so every entry uses all ten digits automatically. Result 961547036829.

**134: carrousel prime with one active digit.** Page best 50 digits.
- Why it works: build the base only from "inactive" digits, then sieve with the Chinese remainder theorem so the four endings 1, 3, 7, 9 avoid small factors. Result 201 digits.

**793: smallest prime where every pair of its digits stands side by side.** Page values for K = 6, 8, 10.
- Why it works: this is a walk through every edge of a complete graph. Searching walks in lexicographic order finds smaller ones.

## Searching only where reasoning allows

**342: die of squares with prime corner sums.** Page best 1330. Exhaustive within derived bounds gives 658, proven minimal.

**356: sets of primes with all pairwise sums different.** Page best 751 / 1409 / 2273. Found 661 / 1297 / 2213 by guided local search.

**359: first N primes in a circle, no shared digits.** Page best 108. Splitting the primes containing a 1 by parity gives 202, which is the proven maximum.

**87: magic squares with A+B+1 or A+B+C prime magic.** Page best 1263 / 3327. Exhaustive over all prime magic squares below 2000 gives 1041 / 789, proven minimal.

**92: pile of prime spheres.** Page best total 2,675,763. Forced remainders mod 3 plus a guided search give a total of 16,561.
