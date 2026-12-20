# Other "prime-generating formula" targets beyond n-of-n univariate polynomials

Scope: directions where (a) a published record/open computational fact exists, (b) a 2-core / 3 GB / one-night budget could plausibly move it, (c) the result is cheaply verifiable. Facts checked on 2026-10-27; small Python sanity checks were run where noted. Items marked [unsure] were not confirmed against a primary source.

## Priority ranking (recommended 2-3)

1. **"k out of N" records of Dress-Landreau (Table 2 of arXiv:1402.7312), degrees 5 and 6.** Well-defined (distinct |P(x)| primes among N consecutive x, Boston-Greenwood normalisation), published, and the authors themselves flag their degree-5/6 entries (84/100, 134/200, 258/500, 429/1000 for deg 5; 83/100, 132/200, 261/500, 404/1000 for deg 6) as *not optimal*. Degree 3/4 entries (87/100, 88/100; 601/1000, 539/1000) are tighter. Beating e.g. 84-of-100 at degree 5 is realistic: the search is a density problem, not a 10^24 lattice problem. Verification: 100 primality tests. Source: https://ar5iv.arxiv.org/html/1402.7312 (my check: 3x^3+x^2-17888x-365413 does give 87/100, confirming the table's convention).
2. **Quadratic "k of 1000" record is apparently already mis-stated in the literature.** Dress-Landreau cite Boston-Greenwood (1995): 9x^2+3x-16229 gives 628 primes on 1000 consecutive x (confirmed numerically). But Ed Pegg's Math Games column (2006) reports Trevorrow's x^2+1151x-1023163 with 699 primes for x=0..1000; I confirmed 699 distinct primes on 0..1000 (and 699 on 1001 values). So the honest record is >= 699, and a focused search (discriminant-driven, see experiment) might push it further; a short note correcting the 628 figure is itself a verifiable contribution. Sources: https://www.mathpuzzle.com/MAA/48-Prime%20Generating%20Polynomials/mathgames_07_17_06.html ; 100-value record 41x^2+33x-43321 = 90/100 (confirmed).
3. **Carlos Rivera's Prime Puzzles "constrained consecutive-prime polynomial" records**, actively updated. Puzzle 1230 (July 2025): longest run of consecutive distinct primes p = P(n) with 1/p having even period; current best 29 (J.M. Rebert, 740n^2-100n+3943, n=-9..19; I verified all 29 prime, distinct, even period). Puzzle 1135: consecutive primes whose decimal digits never alternate parity; best 46 (Kazmenko-Trofimov cubic; a quartic gives 19) - unanswered since posting. These are soft records: a quadratic/cubic search over a few 10^9 candidates with a cheap filter is a one-evening job, and results are published on the site. Sources: https://primepuzzles.net/puzzles/puzz_1230.htm , https://primepuzzles.net/puzzles/puzz_1135.htm

Honourable mention: **Rowland's recurrence, "does 587 appear?"** (below) - cheap, publishable as an OEIS comment, but not a "record".

## Direction-by-direction

### 1. Two or more variables
- No published record of the n-of-n type was found. The classical fact: a binary form of discriminant -163, f(x,y)=x^2+xy+41y^2, is prime at every primitive (gcd(x,y)=1) point with f<41^2 because every prime factor must itself be represented. My check: on the 0..10 grid 64 of 65 primitive points are prime, 0..20: 212/257, 0..40: 713/981 - the "Euler region" is a class-number-1 artefact, fully explained.
- Only recent bivariate paper found is about *whether* a polynomial can be prime at all (arXiv:2405.10519). Multivariable polynomials whose positive range is exactly the primes (Jones-Sato-Wada-Wiens, 26 vars, deg 25; Matiyasevich 10 vars) have "record" notions (fewest variables / lowest degree) but these are theoretical, not search problems.
- Verdict: no record to beat; one could *define* one (e.g. P(x,y) prime on an a x b box, score ab), but it would be a new definition, not a beaten record. Experiment: enumerate forms ax^2+bxy+cy^2+dx+ey+f with |coeffs|<=50 and score the largest all-prime square box; mostly to see whether anything beats the trivial disc=-163 family.

### 2. Polynomial argument running over another sequence (P(k^2), P(2^k), P(p_k))
- Nothing published found (searches for "prime for the first k primes" polynomials returned only the standard univariate records). P(k^2) is just a degree-2d polynomial, so it is subsumed. P(p_k) for consecutive primes p_k would be a new game; there is no record to beat. Verdict: skip unless the aim is to *propose* a notion.

### 3. Exponential / recurrence formulas
- Mills: 2^13-type growth; terms beyond #9 are PRPs under RH; largest known Mills PRP 1,665,461 digits (Batalov 2024). No room for 2 cores. https://en.wikipedia.org/wiki/Formula_for_primes
- Wright, Fridman (Buenos Aires constant), Plouffe 2018 (50 PRPs with r=1.01 from a 500-digit seed): all encode the primes into the constant; no non-trivial record. Conway's PRIMEGAME / Jones polynomials: fixed, nothing to compute.
- **Rowland** a(n)=a(n-1)+gcd(n,a(n-1)), a(1)=7: proven that differences are 1 or prime; open whether every odd prime appears. Published computation: in the first 10,000 non-1 terms the least missing odd prime is 587 (Rowland/Sondow 2008, OEIS A137613; t5k curio). Cloitre (arXiv:2510.18891, 2025-26) proves density-1 results for an LCM analogue and lists open conjectures but reports no new computation. The sequence can be computed fast because prime steps are rare (my check: after a(n)=3n, the next prime p appears exactly (p-1)/2 steps later), so extending to 10^7-10^8 prime outputs overnight is feasible. Contribution: "587 first appears at step ... / still missing after N steps", plus variants a(1)=8 etc. Verifiable by anyone in minutes. https://cs.uwaterloo.ca/journals/JIS/VOL11/Rowland/rowland21.html

### 4. Floor-function formulas, Fortunate numbers, Euclid-Mullin, OEIS open questions
- Willans / Wilson-theorem formulas: nothing to compute.
- **Fortunate numbers** (A005235): Fortune's conjecture (all prime) checked up to n=3000 per Wikipedia (2017 snapshot) [unsure of current b-file range; oeis.org blocked bot access during this research]. Extending to n~3500-4000 means next-prime searches above ~13,000-17,000-digit primorials: each PRP test ~1 s with GMP, a few hundred per n after sieving -> a few minutes per n, so a few hundred new terms overnight is plausible, with PRP (not proven prime) status. Modest, OEIS-grade contribution; verifiable. https://en.wikipedia.org/wiki/Fortunate_number
- **Euclid-Mullin** (A000945): term 52 needs factoring a C335 (ECM effort already at 7557 curves @ B1=43e6). Infeasible. https://oeis.org/wiki/OEIS_sequences_needing_factors
- **Euler primes n^2+n+41 of record size**: 60,000 digits (arXiv:1207.7291, proof via N-1 factorisation using a special shape of n), later 398,204 digits (Broadhurst, 2013, per MathWorld). Needs special-form primality proof machinery; not an overnight target. [unsure whether a newer record exists]

### 5. Arithmetic progressions, Cunningham chains, k-tuplets (the linear case)
- AP-27 (Gahan, PrimeGrid 2019) still the longest; an AP28 search is ongoing (Illinois/PrimeGrid report May 2025). CPAP-10 (1998/2008) is the record; CPAP-11 estimated 10^12x harder. Cunningham chain length 19 (Chermoni-Wroblewski 2014). t5k top-20 "largest AP-k" tables (AP-3..AP-9) are 1,000-390,000-digit primes - PrimeGrid-scale. All infeasible. https://t5k.org/top20/page.php?id=14 , https://en.wikipedia.org/wiki/Cunningham_chain
- Smallest AP-k: A033189 proven for k<=21; A354743 (exactly k primes) at k=19 unknown but needs exhaustive search below 1.4e18 - too heavy. Smallest known 20/21-tuplets (Chermoni-Wroblewski 2015-16, ~30 digits, pzktupel.de) came from years of CPU time. [the pzktupel.de page did not load; status from secondary sources]
- Verdict: nothing accessible here except possibly very specific small constellation puzzles.

### 6. Compositions P(x^2+x+41) and the "repeats allowed" relaxation
- Compositions are just higher-degree univariate polynomials; no separate record exists.
- Repeats allowed: Euler's shift n^2-79n+1601 gives 80 consecutive prime values (40 distinct); Gobbo's 8n^2-488n+7243 gives 61 consecutive (31 distinct); MathWorld lists these as curiosities. Any symmetric polynomial doubles its run, so the notion is degenerate; Boston-Greenwood/Dress-Landreau explicitly adopted "distinct" to kill it. Not a credible record target. https://mathworld.wolfram.com/Prime-GeneratingPolynomial.html

### 7. Rational steps, Gaussian integers, F_q[t]
- P(x/2) etc. is exactly the "rational coefficients, integer-valued" setting Dress-Landreau already use (their deg-5/6 records have denominators 4 and 72), so nothing new.
- Gaussian primes along lines / polynomials over Z[i]: no records found in searches.
- F_q[t]: Bateman-Horn analogue proven for large q (Entin 2016); Bender (2005) shows finiteness phenomena; "irreducible-value-producing" quadratics over F_q[t] correspond to class-number-1 quadratic function fields, a classification problem rather than a search. No run-length records exist; one could define "f(a) irreducible for all a of degree < n", but it is a new game. Low priority.

## Concrete experiments (all fit one night on 2 cores)

E1 (k-of-N, deg 5/6): write C code with the Dress-Landreau normalisation (binomial basis, denominators up to 72), sieve constant term mod small primes, score distinct primes on the best 100-window via a 2^32 sieve table; random-restart hill-climb from their published deg-4 100-record towards degree 5. Target: >=85/100 or >=135/200.

E2 (quadratic k-of-1000): confirm Trevorrow's 699 (done), then search ax^2+bx+c with small a and discriminant restricted to large Hardy-Littlewood constant C(D) (Jacobson-Williams 2003 list). Target: >699 distinct primes on a 1000-window; also report the corrected literature figure.

E3 (Puzzle 1230/1135): enumerate quadratics/cubics with |coeffs|<10^4, filter runs of >=25 primes with a sieve, then apply the period-parity or digit-parity test. Target: >29 (even period) or >46 (non-alternating digits). Submit to primepuzzles.net.

E4 (Rowland): run the recurrence to 10^8+ prime steps using the (p-1)/2 jump; record the first index of each odd prime <= 10^4 and the least missing prime. Target: settle whether 587 appears within the computed range.

E5 (Fortunate numbers): GMP/gmpy2 nextprime on primorials for n>3000 with PRP tests, after first confirming the current OEIS b-file range. Target: a few hundred new terms, all checked prime (PRP).
