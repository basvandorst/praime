# The loops of the primes: four rounds and one principle (22 Dec 2026)

**In short.** Bas asked whether the primes, instead of one sequence with one rhythm, run as parallel loops by last digit (1, 3, 7, 9), each with a cadence of its own. Four pre-registered rounds answer it. (176) The gap from a prime ending in $a$ to the next, ending in $b$, has a shape that depends on the pair: a pair-blind null fails on all 16 pairs, the Hardy–Littlewood law per class passes on all 16 at $10^9$ and $10^{12}$. (177) Each loop alone has a 30-periodic gap law of its own, and the four loops have exactly the same one. (178) The memory of a loop, the information between consecutive loop gaps, is the primes' 0.26965 bits minus the prime 5's term, 0.25555 bits, the same in all four loops. (179) For any modulus $q$ the loop memory is the primes' memory minus the terms of the primes dividing $q$: a ladder 0.270, 0.266 (mod 7), 0.256 (mod 10), 0.020 (mod 3), 0.006 (mod 30) bits, measured in 16 classes at two scales. Everything follows from one principle, stated below and proved within the Hardy–Littlewood model; nothing is left over at this precision. Rounds: [CLASSPAIR_22DEC.md](CLASSPAIR_22DEC.md), [LOOPLAW_22DEC.md](LOOPLAW_22DEC.md), [LOOPMEMORY_22DEC.md](LOOPMEMORY_22DEC.md), [LADDER_22DEC.md](LADDER_22DEC.md).

## The loop principle

Let $q \ge 2$, $a$ coprime to $q$, and call the loop $\mathcal L_{q,a}$ the sequence of primes $p \equiv a \pmod q$. Let $T$ be a statistic of the loop that depends only on patterns of loop members: counts of configurations $\{p, p + h_1, \dots, p + h_k\}$ with all points in the loop (so every $h_i \equiv 0 \pmod q$) together with the condition that given positions $p + h'_j$, also $\equiv 0 \pmod q$, are *not* in the loop. Under the Hardy–Littlewood conjecture (with the usual inclusion–exclusion for the empty positions):

*The expected value of $T$ near $x$ equals the same statistic for the full sequence of primes near $x$, with three replacements: the density $1/\ln x$ becomes $1/(\varphi(q) \ln x)$; the grid of admissible offsets becomes the multiples of $\mathrm{lcm}(2, q)$; and in every singular series the local factor at a prime $p \mid q$ is replaced by its value for a pattern with all points in one class, $(1 - 1/p)^{-(k-1)}$ for $k$ points, a constant. The local factors at $p \nmid q$ are unchanged, and the result does not depend on $a$.*

*Proof.* The singular series of a pattern factorises over primes. For $p \mid q$, every point of the pattern lies in the class $a$, so $\nu_p = 1$ and the factor is $(1 - 1/p)/(1 - 1/p)^k$, independent of the offsets and of $a$. For $p \nmid q$, the offsets $h_i / \mathrm{lcm}(2, q)$ run over all residues mod $p$ as the offsets of the full sequence do, and the class of $a$ mod $p$ is uniform by the Chinese remainder theorem over the classes mod $pq$; the local average is therefore the same function of the offsets as for the primes. The density per loop member is $1/(\varphi(q) \ln x)$ by Dirichlet. Independence of $a$ follows because $a$ enters only through the factors at $p \mid q$, which are constants. $\square$

What this gives, concretely:

- **Gap law of a loop** (round 177): the conditioned expansion with the interior restricted to the loop; the same for every $a$. Tested in 60 and 80 cells per loop at $10^9$ and $10^{12}$, $\chi^2$ at its expectation, homogeneity of the four loops at $-1.4\sigma$.
- **Memory of a loop** (rounds 178–179): round 56's sum $I_\infty = \sum_{p \ge 3} I_p$ loses the terms $p \mid q$. The finite-$\lambda$ comparator is the discrete leading-order law at density $1/(\varphi(q)\lambda)$ on the loop's grid. Tested for $q = 3, 7, 10, 30$ in 20 classes at two scales.
- **Between loops** (round 176): the principle does not apply, because the pattern "prime in class $a$, next prime in class $b$, nothing between" has points in different classes; the cross gaps carry the full class structure of the small primes (which interior offsets the class $a$ kills), and the per-class law of round 47 is what passes.

So the picture Bas asked about is right in one sense and wrong in another. Right: the loops do run on their own, each with its own gap law and its own memory, both different from the primes'. Wrong, or rather simpler than hoped: no loop has a logic of its own that the others lack. The four loops of modulus 10 are interchangeable, and the loop of any modulus is the primes with the modulus' primes struck from every local sum.

## Three more rounds the same day (180–182)

- **Round 180** ([INFO_22DEC.md](INFO_22DEC.md)) closed round 70's open point: the +0.002 bits by which the gap information exceeds the discrete leading-order law is the class-resolved emptiness of the interior; the order-2 conditioned joint law matches the primes and the mod-10 loop to 0.0004 bits with mass 1.0000.
- **Round 181** ([LADDER2_22DEC.md](LADDER2_22DEC.md)): the second constant, what the gap before last adds, follows the same ladder ($J_\infty - \sum_{p \mid q} J_p$; 0.026 bits for a class mod 3 against 0.151), 20 classes within 0.0014 bits after the conditional-shuffle bias control.
- **Round 182** ([ENTROPY_22DEC.md](ENTROPY_22DEC.md)): the gap entropy of a loop is $\log_2(e\lambda) - K_q/\ln 2$ with $K_q = K + \sum_{p \mid q \text{ odd}} \frac{p-2}{p-1}\ln\frac{p-1}{p-2}$ (a class mod 3: exactly half a bit less than the primes); classes equal to 0.0004 bits, the order-2 law within 0.001 bits of every class; the registered discrete comparator was unusable for entropy (a lesson recorded there).

So all three closed constants of the gap sequence (rounds 52, 56, 58) transform under restriction to a residue class by striking the local terms of the modulus, as the principle says.

## Two things the rounds taught about the primes themselves

1. **The gap memory of the primes is the prime 3.** $I_3 = 0.25$ of $I_\infty = 0.27$ bits: consecutive gaps remember, almost entirely, which class mod 3 the current prime is in. Inside one class mod 3 the measured memory is 0.016 bits at $10^{12}$ against 0.305 for the primes (round 179).
2. **Coarseness, not density, sets the finite-size excess.** Round 178's registration expected a loop at density $1/(4\lambda)$ to sit four times closer to its limit than the primes. It sits farther: the right variable is the density per grid step ($4\lambda/10 = 8.3$ against $\lambda/2 = 10.4$ at $10^9$), and the discrete law, which carries the grid, had it right. For modulus 3 the correction even changes sign (the discrete law lies below the limit).

## Status and prior art

Status: computed; the principle is proved within the Hardy–Littlewood model (a conjecture), and every test is exact counting against predictions frozen before the count. The bias of consecutive residues is Lemke Oliver–Soundararajan (2016); gap laws within one residue class, the loop memory constants and the ladder were not found in print by the searches made for rounds 56–86 (the literature was not searched again today).
