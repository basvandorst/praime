# Round 179: the memory ladder of the loops

**In short.** Round 178's derivation says that the primes in one class modulo $q$, read as a sequence of their own, keep the primes' gap memory minus the local terms of the primes dividing $q$: $I_{\text{loop},\infty}(q) = I_\infty - \sum_{p \mid q,\, p \text{ odd}} I_p$, the same in every class. Written down before the count: modulus 7 gives 0.26584 bits, modulus 10 gives 0.25555 (round 178), modulus 3 gives 0.01965, modulus 30 gives 0.00555. The prime 3 carries 0.25 of the primes' 0.27 bits, so a class modulo 3 should have almost no gap memory. Pre-registered ([round179.txt](../../../data/study/preregister/round179.txt)); measured at $10^9$ and $10^{12}$ in every class of the moduli 3, 7 and 30. All readings pass: every class within 0.006 bits of the discrete leading-order law at the loop's density (at $10^{12}$ within 0.0028), the classes of one modulus agree to 0.0002 bits at $10^{12}$, and the ladder's order holds in the data at both scales. The sharpest point: the two classes modulo 3 have 0.0163 and 0.0162 bits of memory at $10^{12}$ where the full primes have 0.3046. Status: computed; the limits are a derivation within the Hardy–Littlewood model. One caveat found by the check: at the bottom of the ladder the estimator's residual bias is 0.0006 bits at $10^9$ (600,000 pairs per class), a third of the excess over the discrete law there; at $10^{12}$ it is negligible.

## The ladder

| sequence | limit (bits) | $I$ at $10^9$ (mean over classes) | discrete law at $10^9$ | $I$ at $10^{12}$ | discrete law at $10^{12}$ | classes | spread at $10^{12}$ |
|---|---|---|---|---|---|---|---|
| all primes (rounds 56, 68) | 0.26965 | 0.31532 | 0.31148 | 0.30461 | 0.30245 | 1 | – |
| modulus 7 | 0.26584 | 0.31917 | 0.31397 | 0.30586 | 0.30317 | 6 | 0.00020 |
| modulus 10 (round 178) | 0.25555 | 0.30712 | 0.30279 | 0.29426 | 0.29217 | 4 | 0.00040 |
| modulus 3 | 0.01965 | 0.01699 | 0.01572 | 0.01625 | 0.01577 | 2 | 0.00005 |
| modulus 30 | 0.00555 | 0.00586 | 0.00414 | 0.00486 | 0.00415 | 8 | 0.00012 |

Code [r179.py](../r179.py) → [r179_q3_1e9.json](../../../data/study/r179_q3_1e9.json), [r179_q7_1e9.json](../../../data/study/r179_q7_1e9.json), [r179_q30_1e9.json](../../../data/study/r179_q30_1e9.json) and the same at 1e12; the modulus-10 row from round 178. Windows $[10^9, 1.1\cdot10^9)$ and $[10^{12}, 1.002\cdot10^{12})$; plug-in information with the Miller–Madow correction, no truncation; discrete law $= \mathfrak S(\{0, D_1, D_1 + D_2\})\, e^{-(D_1 + D_2)/(\varphi(q)\lambda)}$ on multiples of $\mathrm{lcm}(2, q)$.

- **R1** (each class within 0.006 bits of the discrete law): passes in all 16 classes at $10^{12}$ (differences $+0.0005$ for modulus 3, $+0.0026$ to $+0.0028$ for modulus 7, $+0.0006$ to $+0.0008$ for modulus 30). At $10^9$ one class of modulus 7 sits at $+0.00601$, at the rule's edge; the other 15 classes pass ($+0.0012$ to $+0.0055$). The excess over the discrete law has the same sign and size as the primes' own ($+0.0038$ at $10^9$, $+0.0022$ at $10^{12}$; round 70 left its origin open).
- **R2** (classes of one modulus equal): passes everywhere; the spread at $10^{12}$ is 0.00005 to 0.0002 bits.
- **R3** (order of the ladder): modulus 7 $>$ modulus 10 $>$ modulus 3 $>$ modulus 30 in the data at both scales.

The modulus-7 loop remembers slightly *more* than the primes at finite $x$ (0.306 against 0.305 at $10^{12}$) although its limit is lower; that is the grid effect of round 178: the loop is the coarser sequence per step and its finite-size excess is larger. The discrete law has it (0.3032 against the primes' 0.3025).

At the bottom of the ladder the finite-$\lambda$ correction is negative: for modulus 3 the discrete law (0.0157) lies below the limit (0.0197), and the data (0.0163 at $10^{12}$) sit between. The sign flips because with the prime 3 removed the remaining local terms are small and the exponential's discreteness on the coarse grid takes information away rather than adding it.

## Why modulus 3 empties the memory

Round 56: the information one gap carries about the next is a sum over primes of local residue terms, $I_3 = 0.25$ bits and all the rest together 0.02. The term at 3 is the statement that two consecutive gaps avoid $g_1 \equiv g_2 \not\equiv 0 \pmod 3$ (that would put $0, g_1, g_1 + g_2$ in all three classes, one of them the class of 0 mod 3): the gap sequence remembers mostly *which class mod 3 the current prime is in*. Inside one class modulo 3 that is known, and the memory is gone. The same holds for any modulus: the loop of class $a \bmod q$ has the memory of the primes with the primes dividing $q$ struck from the sum, and nothing of the other primes changes, because $D/\mathrm{lcm}(2,q) \bmod p$ is uniform for $p \nmid 2q$.

## Validation

[r179_check.py](../r179_check.py): (1) the four limits by direct enumeration of the local averages (no closed formula), equal to the stored ones; (2) class 1 of each modulus in $[10^9, 10^9 + 2\cdot10^7)$ recounted with `sympy.primerange` and a plain-Python estimator, equal to r179's to $10^{-9}$ bits; (3) the estimator's residual bias: 20 random shuffles of the modulus-30 class-1 gaps (true information 0) give $+0.00064 \pm 0.00007$ bits at $10^9$ (601,777 pairs). This bias is one third of the $+0.0017$ excess over the discrete law at $10^9$ for modulus 30 and explains why that excess shrinks to $+0.0007$ at $10^{12}$ (15 times more pairs). The pass rules are far above it; the ladder's order and the agreement between classes do not depend on it.
