# Problem 92: Multiple covering sets for Sierpinski and Riesel integers

> **In short:** The record was a Sierpinski and a Riesel number with 4 covering sets each; Q1 asked for more. The construction: (1) keep the shared core {3, 5, 7, 13}; (2) add disjoint tails of new primes that cover what the core leaves open; (3) glue them with the Chinese remainder theorem. This gives a Sierpinski and a Riesel number with 8 minimal covering sets each (253 digits), and a 27-digit Sierpinski number with 6. (4) A complete search of k < 2.283·10¹¹ (puzzle 1279) then found far smaller ones: the Sierpinski number 3278650021 and the Riesel number 141719191807 have 6 minimal covering sets each, and no smaller k has five or more.

**Puzzle:** [primepuzzles.net](https://www.primepuzzles.net/problems/prob_092.htm)

**Status:** answered (Q1) · 8 covering sets for a Sierpinski and a Riesel number, 6 for a 27-digit Sierpinski number; 6 for the 10-digit Sierpinski number 3278650021 and the 12-digit Riesel number 141719191807 (least with five or more, for covering primes with ord_p(2) | 10080); all verified from k alone

## The question

A Sierpinski number k makes k·2ⁿ + 1 composite for every n ≥ 1, a Riesel number makes k·2ⁿ − 1 composite. A covering set is a finite set of primes such that every n has one of them dividing k·2ⁿ ± 1. Emilia Gurisatti found numbers with 3 distinct covering sets (OEIS A394518, A394519), and then:

- Sierpinski 218164505156603 with four: {3, 5, 7, 13, 19, 37, 73}, {3, 5, 7, 13, 17, 241}, {3, 5, 7, 13, 19, 37, 109}, {3, 5, 7, 13, 97, 241, 257};
- Riesel 16107442173648029 with the same four sets.

Q1: "Can you find Sierpinski or Riesel integers with more than 4 covering sets?" Arkadiusz Wesołowski added a construction with two disjoint covering sets (153 digits), and Gurisatti found Brier numbers with two (Q2). Puzzle 1279 (August 2026) asks for the least S or R integer with five.

## Record vs ours

| | Sierpinski | Riesel |
|---|---|---|
| Gurisatti (2026) | 4 sets (15 digits) | 4 sets (17 digits) |
| **Ours** | **8 sets** (253 digits); **6 sets with 27 digits**; **6 sets: 3278650021** | **8 sets** (253 digits); **6 sets: 141719191807** |

## The math

| # | Claim | Why | Validated |
|---|---|---|---|
| 1 | for fixed k, a prime p divides k·2ⁿ + s exactly for n ≡ r (mod ord_p 2), where 2^r ≡ −s/k (mod p), or for no n at all | 2ⁿ runs through ⟨2⟩ mod p | recomputed from k for every prime used |
| 2 | Gurisatti's core {3, 5, 7, 13} leaves exactly 1/12 of the classes n mod 720720 uncovered | classes 0 (mod 2), 3 (mod 4), 2 (mod 3), 9 (mod 12) for her Sierpinski number | computed |
| 3 | any set of primes, each with a chosen class, that covers those leftover classes is a "tail"; core + tail is a covering set | — | each set checked to cover all n mod 720720 |
| 4 | tails built from pairwise disjoint primes are compatible: each prime fixes k mod p, so CRT gives one k for all of them | Chinese remainder theorem | the k's below |
| 5 | each core + tail is minimal: dropping any prime uncovers some class | — | checked |
| 6 | among primes below 2·10⁷ whose order of 2 divides 720720, 8 disjoint tails fit (greedy) | the remaining "capacity" Σ 1/ord ≈ 2.8 against 1/12 per tail | constructed |

Our tool reproduces Gurisatti's 4 sets for her number. Among primes below 2·10⁷ with order dividing 720720 it finds no fifth, so her 4 is exact for that prime range.

**The eight tails** (Sierpinski; the Riesel tails are the same up to small changes in the third and sixth):
1. {17, 241};
2. {19, 37, 73};
3. {109, 257, 433, 673, 38737};
4. {11, 31, 41, 151, 331};
5. {29, 43, 113, 127, 337, 1429, 5419};
6. a 23-prime tail from 61 up to 18837001;
7. {23, 67, 89, 353, 397, 683, 2113, 7393, 20857, 312709, 599479, 4327489};
8. {53, 79, 157, 313, 937, 1249, 1613, 2731, 3121, 4993, 6553, 8191, 21841, 86113, 94849, 121369, 858001}.

The numbers k are in [`writeup/data/prob92_k_S.txt`](data/prob92_k_S.txt) and `prob92_k_R.txt`.

**Six sets with 27 digits.** Keep Gurisatti's Sierpinski number modulo her 12 primes, add tail 4, and take the least odd k in the resulting class modulo the product of the 17 primes: k = 660664662814032650416080443. It has six minimal covering sets: her four, {3, 5, 7, 11, 13, 31, 41, 151, 331}, and {3, 5, 7, 11, 13, 31, 41, 61, 151}. The sixth was found by Carlos Rivera (December 2026); we first counted five. It arises by chance: 331 covers n ≡ 7 (mod 30), that is n ≡ 7 or 37 (mod 60), and the other primes of the set already cover n ≡ 7 (mod 60). The prime 61 (ord 60) covers n ≡ 37 (mod 60) for this k, so it can replace 331. The construction does not fix k mod 61, so this happens with chance 1/61. A full count over the 97 primes p < 2³² with ord_p(2) | 10080 gives exactly these six. This is not claimed to be the least such k, and it is not: see the next paragraph.

**Six sets with 10 digits (search, puzzle 1279).** A sieve over all odd k < 2.283·10¹¹ lists every minimal covering set drawn from the 97 primes p < 2³² with ord_p(2) | 10080 ([puzzle 1279](1279.md)). The Sierpinski number 3278650021 has six: {3, 5, 7, 13, 19, 37, 73}, {3, 5, 7, 13, 19, 37, 109}, {3, 5, 7, 13, 17, 19, 37, 433}, {3, 5, 7, 17, 19, 37, 73, 241}, {3, 5, 7, 17, 19, 37, 109, 241}, {3, 5, 7, 17, 19, 37, 241, 433}. It is the least Sierpinski number with three or more sets. The Riesel number 141719191807 also has six and is the least Riesel number with five or more. Gurisatti's 4-set numbers are therefore far from the least: below 2.283·10¹¹ there are 46 Sierpinski and 53 Riesel numbers with exactly four sets, the least being 5925639767 and 5293035749.

**Q3 (significance).** Multiple covering sets cost almost nothing once the core leaves a small remainder. Any number of tails can be glued, so the number of covering sets of a Sierpinski number is unbounded. The interesting questions are the least k with m sets, and how many sets the known small Sierpinski and Riesel numbers have. The verification tool here answers the second question for any given k.

## Validation

[`writeup/code/prob92_verify.py`](code/prob92_verify.py) (under a second) recomputes, from each k alone, the class of every prime used. It checks that each of the 8 (Sierpinski), 8 (Riesel) and 6 (27-digit) sets covers all n mod 720720 and is minimal, that the 6 are all the minimal covering sets of the 27-digit k over the 97 primes of [puzzle 1279](1279.md), and that k·2ⁿ ± 1 has a covering factor below itself for n < 3000. [`writeup/code/prob92_build.py`](code/prob92_build.py) rebuilds the 253-digit numbers.

The six-set numbers 3278650021 and 141719191807, and all 197 numbers with three or more sets below 2.283·10¹¹, are checked by [`writeup/code/p1279_validate.py`](code/p1279_validate.py): every set is rechecked on all n mod its period, it must be minimal, and the list of minimal sets is complete for the prime list.
