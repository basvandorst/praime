# Substring primes (Dutch: Deelpriemen)

Page of 11 December 2026. Kind: interactive tool. Cut a number into contiguous digit substrings and test each for a property; count the numbers that contain no substring with that property.

## What it shows

- A number is typed or chosen (the start example is $636 \times 3737 = 2{,}376{,}732$); every contiguous substring is tested for a chosen property, and the hits are highlighted.
- Properties on offer: prime, square, cube, Fibonacci, power of 2, power of 3, triangular, Lucas, factorial, Catalan, twin prime, palindromic prime, divisible by $m$. Bases 2 to 16.
- A counter: per digit length, how many numbers have no substring with the property. The count stops at 250,000 numbers per length or above $2^{50}$. Primality is a sieve to $10^7$ followed by deterministic Miller-Rabin on big integers.
- Presets "binary: always prime" and "base 3: always prime" show that in small bases every number above a small bound contains a prime substring.

## Claims and numbers

- Shallit's 26 minimal primes in base 10: 2, 3, 5, 7, 11, 19, 41, 61, 89, 409, 449, 499, 881, 991, 6469, 6949, 9001, 9049, 9649, 9949, 60649, 666649, 946669, 60000049, 66000049, 66600049. Every prime written in base 10 contains one of them as a subsequence (Shallit 1996). The page states this as the theoretical backdrop: for subsequences the set of "prime-free" numbers is finite by Higman's lemma; for contiguous substrings it is not (any string of 0, 4, 6, 8 has no prime substring).

## Insights stated

- Substrings and subsequences behave differently: the subsequence problem is closed by a finite list, the substring problem leaves infinitely many prime-free numbers in base 10 but almost none in base 2 or 3.

## Relation to the repo

Related to the string puzzles solved with SAT in `../../` (prime substrings and minimal primes); no code of its own in the repo.
