# What gives a prime away? (Dutch: Wat verraadt een priemgetal?)

Page of 22 November 2026. Kind: written analysis (a document, no interaction) of the 93 "indicators" of an earlier interactive table of the numbers 1 to 256, in which every number is drawn as a row of dots under each indicator. The analysis re-ran the table's own code outside the browser, scored every indicator as a prime detector, searched for pairs of indicators that detect primes exactly, and followed the best pair into a computational hunt for a Baillie-PSW counterexample.

## Method

- For every indicator and every $n \le 256$ the drawn output was reduced to five features: number of red dots, number of grey dots, the printed value, whether the rightmost dot is red, position of the first red dot from the right.
- Each feature was tested with simple rules (equal to, at least, at most a value), and also with rules relative to $n$ (value equal to $n-1$, value divides $n-1$).
- Two scoring sets: all of 1-256 (54 primes, 202 others; "odd" alone removes 127 of the 202) and the honest set of odd numbers 3-255 (53 odd primes, 74 odd composites). Score = false alarms plus missed primes of the best rule.
- Promising rules were re-tested outside the table, up to 2 million and in places to $10^8$.

## Claims and numbers

- Three indicators of the original table that looked prime-like (hyperbinary partitions, the bits of $n \oplus (n-1)$, an XOR variant of Goldbach) measure only parity: they hold for all 53 odd primes and all 74 odd composites. Hyperbinary hides a second sieve: the first number of its fraction is even exactly when $3 \mid n$. The XOR-Goldbach count at odd $n$ is a disguised twin test: it asks whether $n \oplus 2$ is prime, which is $n+2$ for $n \equiv 1 \pmod 4$ and $n-2$ for $n \equiv 3 \pmod 4$.
- Of 93 indicators, 25 detect primes with at most 10 errors on the odd set; 55 make 36 or more errors. The 25 fall into five mechanisms: the definition itself (divisor count, $\sigma$, $\varphi(n) = n-1$); $n$ sitting in its own row (the rightmost dot tests "is $n$ prime"); trial division by primes up to 15 (works only because every composite to 256 has a factor at most 15); genuine theorems (Fermat base 2, binary period of $1/n$ dividing $n-1$, order of 2 dividing $n-1$, exactly $(n-1)/2$ nonzero squares mod $n$, Pisano period dividing $n-1$ or $2(n+1)$); analytic (primes from zeta zeros, 5 errors with 500 zeros).
- Three indicators are one theorem in disguise: Fermat base 2, the binary period of $1/n$, and "$n$ divides $2^k-1$" all show whether $2^{n-1} \equiv 1 \pmod n$.
- "Squares mod $n$" is an exact prime test for every $n$: an odd prime has exactly $(n-1)/2$ nonzero quadratic residues, and $n = pq$ would need $(p-1)(q-1) = 0$.
- Combination 1 (probable prime): Legendre symbol $(n/5) = -1$, Fermat base 2, and $n \mid F(n+1)$. Counts of odd non-multiples of 5 to $10^8$ passing each test while composite:

  | test | composites passing | first |
  |---|---|---|
  | Fermat base 2 | 1854 | $341 = 11 \cdot 31$ |
  | Fibonacci, $(n/5) = -1$ | 511 | $323 = 17 \cdot 19$ |
  | Fibonacci, $(n/5) = +1$ | 949 | $1891 = 31 \cdot 61$ |
  | both, $(n/5) = +1$ | 134 | $6601 = 7 \cdot 23 \cdot 41$ |
  | both, $(n/5) = -1$ | 0 | none known |

  This is the 1980 PSW challenge (620 dollar prize, never paid). The complementarity is structural: Fermat liars sit just above multiples of small numbers (residue $+1$), Fibonacci liars just below (residue $-1$), and the Legendre symbol fixes the direction in which they collide.
- Combination 2 (proved prime): Lucas's theorem. An element of order exactly $n-1$ proves primality; the order is checked by factoring $n-1$ and recursing (Pratt tree). The hardest proof in the table is 139 ($138 = 2 \cdot 3 \cdot 23$, five primes in the tree); the mean tree has 2.9 primes. Smallest primitive roots over the 53 odd primes to 256: 2 for 24 primes, 3 for 12, 5 for 8, 6 for 5, 7 for 3, 19 for one (191). The share 24/53 matches Artin's constant: to 2 million, 55,744 of 148,932 primes have 2 as a primitive root, 37.43 % against 0.3740.
- Combination 3 (analytic): the jump of $\psi$ between $n - \tfrac12$ and $n + \tfrac12$ computed from zeta zeros, together with $\mu(n) = -1$. With 500 zeros one error (231); from 750 zeros error-free to 256; the noise of the truncated sum grows like $\sqrt n$ divided by the number of zeros (5 errors in 513-1000 and 56 in 1001-2000 with 3000 zeros). The Möbius half is needed because the explicit formula jumps at every prime power.
- Automatic pair search: 36 error-free pairs among indicators that each make at least three errors. In 32 of them one half recognises prime powers (blind only to 9, 25, 27, 49, 81, 121, 125, 169, 243) and the other recognises squarefree numbers (Möbius $-1$, Liouville $-1$, or Mertens step nonzero). A prime is exactly a prime power that is squarefree: the definition split into two halves. No pair of weak indicators ever becomes strong; their errors overlap too much.
- The jump from row $p-1$ to row $p$: four counters and walks (prime count, a popcount walk, the mod 4 race, $R(n) - \pi(n)$) step at every prime and only there (0 errors on the jump against 35-50 on the row itself). The row $p-1$ alone reduces the errors only from 53 to 33, yet $p-1$ is the key in every proof (Pratt, Fermat, Fibonacci).
- Law of small numbers: seven rules that are perfect to 256 break later, at 289 ($17^2$, trial division to 16), 323 (first Fibonacci liar), 341 (first base-2 Fermat liar), 2809 ($53^2$, divisors only checked to 50), and $2{,}508{,}013 = 53 \cdot 79 \cdot 599$ (a Carmichael number with no small factor, passes all bases 2-51). Rules that never break: $\varphi(n) = n-1$, two divisors, $\sigma(n) - n = 1$, $(n-1)/2$ squares, Lucas's theorem.
- Better solutions, measured: strong Fermat base 2 is fooled by 488 odd composites to $10^8$, strong Lucas with Selfridge's parameter by 505, both together by 0 (Baillie-PSW). Pocklington with recursion on the large cofactor, on the 5720 primes in $[10^{15}, 10^{15} + 200{,}000]$: trial-dividing $n-1$ to $10^6$ proves 95.5 % in 8.3 s against 35.9 s for complete factoring; without the recursion the same bounds reach only 30 %. Fixed witnesses 2, 325, 9375, 28178, 450775, 9780504, 1795265022 are exact below $2^{64}$.
- Six other angles, computed: Pascal's row $n$ mod $n$ (exact; stops at the smallest prime factor, so it is trial division in disguise, checked to 5000; AKS is its polynomial-time descendant); Wilson (exact, $n-2$ multiplications); Perrin (only 5 odd liars to $10^8$, first 271,441, but $27{,}664{,}033 = 3037 \cdot 9109$ fools Perrin and Fermat together, so a test with few liars is a worse partner than one that fails in the opposite direction); counting necklaces (exactly Fermat); star polygons $\{n/k\}$ (exactly gcd); machine learning on the bits of odd numbers below $2^{19}$, tested on $2^{19}$-$2^{20}$ where 14.7 % are prime: gradient boosting 15.4 % precision at 0.4 % recall, a 2x128 network 10.5 %, and with divisibility by 3-31 as input 48.2 %, equal to the sieve itself.
- Hunt for a PSW counterexample: products of primes $p$ with $(p/5) = -1$, $p - 1 \mid L_1$, $p + 1 \mid L_2$, odd number of factors, $n \equiv 1 \pmod{L_1}$, $n \equiv -1 \pmod{L_2}$ (the Chen-Greene construction). Each half alone is easy (200,000 Fermat liars in 5 s, smallest 4,767,841; 20,801 numbers meeting the Fibonacci condition, none passing Fermat). The lottery: 31,421,348 candidates of 33-108 digits from eight choices of $L_2$, zero hits; in the best near miss Fermat held for 2 of 17 factors. Reason: $n - 1 = (n+1) - 2$ shares no odd factor with $L_2$, so any factor 3, 7 or 11 in the order of 2 mod $p$ kills the Fermat side.
- Size needed. The construction crosses 1 usable prime per bit of search space at primes to $10^{10}$ with factors to 3000 (4854 primes, 4762 bits, ratio 1.02; about $2^{92}$ expected solutions); factors to 300 stall at 0.25 by Størmer's theorem; the ratio grows about 1.6x per decade of range at bound 3000 (0.36, 0.63, 1.02, 1.58). The count formula $2^{\#\text{primes}}/\text{search space}$ was checked on two small instances to within 0.5 % (predicted 745,654 vs 746,201; 20,713 vs 20,801). Replacing $p \pm 1$ by the order of 2 and the Fibonacci rank raises the ratio by 37-48 % (1.49 at $10^{10}$, 3000; 2.08 at $10^{10}$, 10,000). Finding a solution is a dense subset-product problem of about 4800 bits; a pairing sieve removed 92 of 4772 bits in 8 rounds and then ran out of disjoint pairs.
- Two errors found in the original table: two buttons shared one data key so one mode was unreachable, and a hard-coded calendar date.

## Insights stated

- A prime detector made of two halves works when the halves fail in opposite directions, not when both are individually good.
- Every exact pair found is the definition "prime power and squarefree" split in two.
- A table to 256 cannot judge a primality test: the first real traps (289, 323, 341, 561) lie just outside it.
- PSW counterexamples very probably exist at a few thousand primes around $10^{10}$ but sit behind a hard knapsack with roughly as many bits as primes.

## Relation to the repo

The primality-test facts (Fermat and Lucas liars, Artin's constant) touch `../../../../FACTS.md`; the PSW hunt has no code in the repo.
