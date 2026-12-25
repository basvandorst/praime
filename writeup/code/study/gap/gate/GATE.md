# Prior-art gate for GAP_25DEC.md, statements S1-S4 (25 Dec 2026)
Method: 14 web searches by mathematical content only (search-result summaries; NO full text was fetched, so every verdict is "from titles/abstracts/snippets"). Nothing here supports a novelty claim beyond "not found in the sources seen".

## S1  R(z) = h(s)/s, s = 1/(u omega(u))  -- NOT FOUND (ingredients classical)
Queries: (1) entropy of prime gaps conditional on residues modulo primorial Buchstab binary entropy; (2) arXiv entropy prime gap distribution Cramér model log(e ln x) bits sieve level; (3) "Prime Successor Irreducibility" 2605.12504 entropy conditional residues; (4) zenodo/github prime gap conditional entropy given p mod primorial wheel bits rough numbers geometric.
Seen: arXiv 2605.12504 (Kolmogorov/Shannon lower bounds on gap entropy in dyadic intervals; no mod-primorial conditioning in the snippets; TO READ in full, closest); arXiv 1606.08293 (Shannon entropy of gap sets, empirical); arXiv 1808.00572 (jumping champions with information-theoretic tools); cond-mat/0303110 (entropy and correlations of gaps); PMC7512624 (Renyi entropies of prime residue blocks); arXiv 1604.02443 (sieve gap cycles); Zenodo 19886656, 19651352 (primorial-wheel ledgers, geometric approximations, not an entropy budget); arXiv 2110.15271 (withdrawn).
Classical: Buchstab density of rough numbers; geometric-law entropy h(s)/s; Cramér entropy log2(e ln x).
Not found: the combination as a budget curve with endpoint at sqrt x.

## S2  previous gap carries sum_{l>z} 1/(2 ln2 (1-s) l^3) bits given p mod z#  -- PARTLY
Queries: (1) Lemke Oliver Soundararajan bias conditional independence gaps given residue modulo primorial mutual information; (2) mutual information consecutive prime gaps Hardy-Littlewood triple correlation bits arXiv; (3) consecutive gaps independent after conditioning on small-prime residues jumping champions Odlyzko-Rubinstein-Wolf; (4) the zenodo/github query of S1.
Seen: arXiv 1603.03720 (LOS: bias explained by HL k-tuples, dominant term from a_{i+1} = a_i mod q; i.e. the bias IS a small-modulus singular-series effect: classical in substance); arXiv 2405.03540, 1604.02443 (biases dominated by gaps 2, 4, 6; sieve-cycle view); cond-mat/0303110 (anticorrelation at short range); an unverified record (synapsesocial W7143017529) quoting ~0.78 bits mutual information of normalised consecutive gaps at 1e10 (unconditional, different normalisation; unread).
Not found: a conditional mutual information given p mod z#, or the 1/l^3 law.

## S3  count-oracle proposition  -- PARTLY (two of three parts classical)
Queries: (1) Polymath4 parity pi(x) binary search next prime interval odd number of primes; (2) next prime via pi(x) binary search complexity Lagarias-Odlyzko mathoverflow; (3) mathoverflow parity of pi(x) next prime zero or two primes count modulo m oracle; (4) covered by arXiv hits of (2).
IN PRINT: parity bisection finds A prime from an interval with odd prime count (Tao-Croot-Helfgott, arXiv 1009.3956, Thm 1.2 and intro; Nielsen's blog summary: bisection needs endpoints of different parity). Exact-count binary search with O(log) oracle calls: arXiv 2510.16285 (nth prime in O(T_pi log n)). Lelechenko arXiv 1305.1639: a test "interval contains any prime" gives a prime by dichotomy.
To read: MathOverflow question 313999 (parity of pi and a prime-gap question, cited in arXiv 2308.07205).
Not found: the mod-m statement with D(m) (admissible-tuple diameter) and the query count g/D(m) + log2 D(m); the explicit lower bound "one parity query between every two candidates" for the NEXT prime (elementary; likely folklore).

## S4  zeros to height 1.5 x; location at 5.9 x/g2  -- PARTLY (scaling classical, constants not found)
Queries: (1) explicit formula number of zeta zeros needed to locate individual primes height T proportional to x Gaussian kernel; (2) mathoverflow how many zeros to determine primes up to x exactly truncation T ~ x; (3) Lagarias-Odlyzko kernel width zeros height sieve interval tradeoff Galway Gaussian kernel; (4) github/zenodo zeta zeros reconstruct primes number of zeros uncertainty principle.
Classical: the width/height tradeoff of the analytic method (Lagarias-Odlyzko 1987; Galway thesis; Platt arXiv 1203.5712: zeros to height 2.1e10 dictated a sieve of width 6e15 at x = 1e24, i.e. width * T ~ x * const; Büthe arXiv 1410.7008). So "resolution w costs T ~ x/w" is in print in substance.
CONFLICT TO READ: arXiv 2506.22634 ("A rigorous error bound for the TG kernel in prime counting") claims pi(x) by rounding from ~1200 zeros at x ~ 1e108. Unread; it contradicts the time-bandwidth law unless a sieve/edge term is hidden; must be read before S4 is stated as a law.
Not found: the constants 1.5 x and 5.9 x/g2, the dependence on the following gap g2.

URLs: arxiv.org/abs/1009.3956, 1305.1639, 2510.16285, 2308.07205, 1603.03720, 2405.03540, 1604.02443, 2605.12504, 1606.08293, 1808.00572, cond-mat/0303110, 1203.5712, 1410.7008, 2506.22634; zenodo.org/records/19886656, 19651352; mathoverflow.net/questions/313999; michaelnielsen.org/blog/?p=664; dept.math.lsa.umich.edu/~lagarias/doc/compute.pdf
