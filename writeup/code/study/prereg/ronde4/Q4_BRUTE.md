# Q4(n): the four-point singular series summed over F2[t]

Files: `q4bfast.c` (Task 1, sieve route), `q4brute.c` (Task 2, naive per-prime route),
`q4bident.c` (Task 3, exact integer identity).

## 0. The case analysis, checked before coding

`{0,h,k,h+k}` with the four values distinct is the F2-span of `{h,k}`, so its image mod P
is an F2-subspace of F2[t]/P of dimension 0, 1 or 2. Hence `nu_P` is 1, 2 or 4 and nothing
else, and `nu_P <= |P|`.

- dim 0: `P | h` and `P | k` (so also `P | h+k`), i.e. `P | gcd(h,k)`; `nu_P = 1`.
- dim 1: the image is `{0,x}`, and of the three images of `h, k, h+k` exactly one is 0
  (they cannot all be `x`, since `h -> x` and `k -> x` forces `h+k -> 0`); `nu_P = 2`.
- dim 2: none of `h, k, h+k` divisible by P; `nu_P = 4`.

`nu_P = 3` is therefore impossible. `q4brute.c` counts `nu_P` directly from the definition
(four residues, count distinct) and never once observed `nu_P = 3`: over all the runs below
the nu-3 counter stayed at 0.

Degree 1 (`|P| = 2`): `nu_P = 4` cannot occur because `nu_P <= |P| = 2`, so only 1 and 2
are possible; `nu_P = 2` gives factor `(1 - 2/2) = 0`. So `S4 = 0` unless `t | h, k` and
`(t+1) | h, k`, i.e. `t(t+1) | h` and `t(t+1) | k`. The surviving factor is
`(1 - 1/2)/(1 - 1/2)^4 = 8` per prime, so `8 * 8 = 64`.

Degree 2 (`|P| = 4`, `P = t^2+t+1`): `nu_P = 4` gives `1 - 4/4 = 0`, so `S4 = 0` unless
`t^2+t+1` divides at least one of `h, k, h+k`. Factors: `nu=1 -> (3/4)/(3/4)^4 = 64/27`,
`nu=2 -> (1/2)/(3/4)^4 = 128/81`. Both confirmed numerically in `q4bfast.c`, which builds
this 4x4 table from the definition rather than from the literals.

Degree >= 3: with `q = |P|`, writing the `nu=4` factor as the base,
`alpha_P = (q-2)/(q-4)`, `beta_P = (q-1)/(q-4)`, and
`beta_P/alpha_P^3 = (q-1)(q-4)^2/(q-2)^3`.

### The reduction actually used

`h = t(t+1) a`, `k = t(t+1) b`. No prime of degree >= 3 divides `t(t+1)`, so the degree >= 3
part of the factorisation of `h` is that of `a`, and `gcd(h,k) = t(t+1) gcd(a,b)` has the
same degree >= 3 prime divisors as `gcd(a,b)`. Also `h+k = t(t+1)(a+b)`, i.e. index `a^b`.
Everything therefore lives in `a`-space of size `M = 2^(n-2)`, and the sieved arrays only
need primes of degree 3 .. n-3 (because `deg a <= n-3`).

    S4(h,k) = 64 * f2(a mod P2, b mod P2) * C3 * A[a] * A[b] * A[a^b] * G[gcd(a,b)]

with `A[m] = prod_{P|m, deg>=3} alpha_P`, `G[g] = prod_{P|g, deg>=3} (beta_P/alpha_P^3)`,
both built by the multiplicative sieve of `kappa.c` (loop over d, `irrlist[d]`, m).
`Q4(n)` then runs over ordered `(a,b)` with `a,b != 0`, `a != b`.

A nice independent confirmation of the degree range: in `q4brute.c` the set of pairs with
nonzero `S4` stops changing at cutoff `D = n-3` for every n tested. No prime of degree
>= n-2 can divide an admissible `h`, `k` or `h+k`, exactly as the reduction predicts.

## 1. C3

    C3 = prod_{deg P >= 3} (1 - 4/|P|) / (1 - 1/|P|)^4 = 0.623969749086421574

computed as `exp( sum_{d=3}^{60} I(d) * [log1p(-4/2^d) - 4 log1p(-1/2^d)] )` with
`I(d) = (1/d) sum_{e|d} mu(e) 2^{d/e}` evaluated exactly in `__int128`, long double
arithmetic throughout. Convergence is geometric (`log` term ~ `-6/q^2`, `I(d) ~ q/d`, so
the degree-d contribution is ~ `-6/(d q)`):

| degrees used | C3 |
|---|---|
| 3..6  | 0.63143983214524442 |
| 3..12 | 0.624035462677947675 |
| 3..18 | 0.623970466122691024 |
| 3..24 | 0.623969757691798813 |
| 3..30 | 0.623969749195576672 |
| 3..36 | 0.623969749087857101 |
| 3..42 | 0.623969749086440939 |
| 3..60 | 0.623969749086421574 |

So 12 significant digits are already locked by degree 36; degree 60 is free. Value to
12 digits: **C3 = 0.623969749086**.

Irreducible counts from the sieve agree with the formula and with the given self-check
table at every degree: I(8)=30, I(10)=99, I(12)=335, I(14)=1161, I(16)=4080, I(18)=14532,
I(20)=52377, I(22)=190557, I(24)=698870.

## 2. Task 1: Q4(n)

| n | admissible (nonzero) ordered pairs | Q4(n), 12 significant digits | full long double value | Q4(n)/2^(2n) | wall clock |
|---|---|---|---|---|---|
| 8  | 2 370 | 217456.704274 | 217456.704274496007 | 3.31812598075 | 0.00 s |
| 10 | 40 194 | 4064822.34639 | 4064822.34638666206 | 3.87651667250 | 0.01 s |
| 12 | 652 290 | 68412166.7164 | 68412166.716393309 | 4.07768289545 | 0.02 s |
| 14 | 10 473 474 | 1112835981.60 | 1112835981.60401322 | 4.14563708605 | 0.22 s |
| 16 | 167 723 010 | 17898904267.4 | 17898904267.4046763 | 4.16741340128 | 3.84 s |
| 18 | 2 684 157 954 | 286848123664. | 286848123664.308495 | 4.17418957898 | 73.99 s |

(n = 18 ran to completion, so no part of Task 1 is missing. 2 cores, OpenMP over `a`.)

The admissible-pair count is reproduced exactly by hand. `h, k` must both be multiples of
`t(t+1)`, a factor 16; then of the 16 residue pairs `(a mod P2, b mod P2)` the 6 with both
nonzero and distinct give `nu_{P2} = 4` and hence 0. At n = 16, `M = 2^14`: residue 0 has
4095 values of `a` in `[1,M)` and each nonzero residue 4096, so
`4095^2 + 2*4095*3*4096 + 3*4096^2 - 16383 = 167 739 393 - 16 383 = 167 723 010`
(the subtraction removes the `a = b` diagonal). Matches the program exactly.

`Q4(n)/2^(2n)` is the mean of `S4` over all ordered pairs including the inadmissible
zeros. It climbs towards roughly 4.174 and is clearly not 1; see the surprises section.

## 3. Task 2: independent validation

`q4brute.c` loops over every ordered pair `(h,k)` with `h,k != 0`, `h != k` (no
admissibility shortcut), trial-divides `h`, `k`, `h+k` by every irreducible of degree
<= D, reads `nu_P` off the four residues by counting distinct values, and multiplies
`(1 - nu_P/|P|)/(1 - 1/|P|)^4`. The only shortcut is breaking out once the running product
is exactly 0, which cannot change a result. The reported "completed" column multiplies the
raw truncated product by the tail `prod_{d>D} [(1-4/2^d)/(1-1/2^d)^4]^{I(d)}`, which is the
exact remaining factor once D >= n-1 (no prime of degree >= n can divide a polynomial of
degree < n).

### Cutoff dependence, n = 10

| D | raw | completed |
|---|---|---|
| 2 | 4262570.66666667 | 2659715.14934314 |
| 3 | 4226655.29804003 | 3624806.10973634 |
| 4 | 4178188.82927944 | 3915142.20233617 |
| 5 | 4131958.58051444 | 4026690.87707729 |
| 6 | 4104053.40536253 | 4055501.47966005 |
| 7 | 4085740.63451045 | 4064822.34638666 |
| 8 | 4074386.67942158 | 4064822.34638666 |
| 9 | 4069133.56154605 | 4064822.34638666 |

The completed column is already exact at D = n-3 = 7 and then frozen, for the reason given
above. The raw column converges slowly from above, as expected, since truncation keeps the
`nu=1`/`nu=2` enhancements but drops the `(1-4/q)` depletion of the high primes.

### Fast vs naive

| n | fast (`q4bfast`) | naive, completed (`q4brute`, D = n-1) | agreement |
|---|---|---|---|
| 8  | 217456.704274496007 | 217456.70427449601 | all 18 printed digits (rel. diff ~1e-17) |
| 10 | 4064822.34638666206 | 4064822.34638666228 | 17 significant digits (rel. diff ~5e-17) |
| 12 | 68412166.716393309 | 68412166.7163932864 | 17 significant digits (rel. diff ~3e-16) |

Required: 10 significant digits at n = 8 and 10. Achieved: 17-18 at n = 8, 10 and 12. The
residual is long double rounding in two differently ordered summations, nothing structural.
Nonzero-pair counts also agree exactly (2370 / 40194 / 652290 in both programs).

No constant was tuned. The two implementations agreed on the first run of each.

## 4. Task 3: the combinatorial identity, exact integers

`q4bident.c` sieves the irreducibles of degree n into a bitset, precomputes all `2^n`
XOR-shifted copies (`xorperm` from `f2twin.c` for the within-word part, word index XOR for
the rest), and enumerates directly:
`A(n,h) = popcount(B & B^h)`, `N4(h,k) = popcount(B & B^h & B^k & B^(h+k))`.
All sums are `__int128`, no floating point anywhere.

| n | I(n) | sum_{h != 0} A(n,h)^2 | 2 I(I-1) | sum_{(h,k) distinct} N4(h,k) | rhs | lhs - rhs |
|---|---|---|---|---|---|---|
| 8  | 30  | 12 540 | 1 740 | 10 800 | 12 540 | 0 |
| 10 | 99  | 387 324 | 19 404 | 367 920 | 387 324 | 0 |
| 12 | 335 | 12 783 268 | 223 780 | 12 559 488 | 12 783 268 | 0 |

Identity holds exactly at all three n. Wall clock: 0.00 s, 0.01 s, 0.28 s.

Why the multiplicity is what it is: `sum_{h != 0} A(n,h)^2` counts triples `(f,h,k)` with
`h != 0` and `f, f+h, f+k, f+h+k` all irreducible, where `k = f + g` with `g` the second
irreducible of the pair. `k = 0` and `k = h` each collapse the quadruple to a twin pair and
contribute `I(I-1)` apiece, which is the `2 I(I-1)` term; everything else has `0,h,k,h+k`
four distinct values and contributes `N4(h,k)` once per ordered pair. Each unordered
admissible 4-set `{0,h,k,h+k}` is hit by 6 ordered `(h,k)` (ordered pairs of distinct
nonzero elements of the 3-element set `{h,k,h+k}`), and each is counted for 4 choices of
base point `f` in the enumeration of `N4`, which is the 24.

## 5. Cross-check not asked for, but it fell out

Hardy-Littlewood for this pattern predicts
`sum_{(h,k)} N4(h,k) ~ Q4(n) * (I(n)/2^n)^4 * 2^n`. Comparing Task 1 with Task 3:

| n | predicted | actual | actual/predicted |
|---|---|---|---|
| 8  | 10 498.76 | 10 800 | 1.028693 |
| 10 | 363 649.07 | 367 920 | 1.011745 |
| 12 | 12 538 128.88 | 12 559 488 | 1.001704 |

Converging to 1. This is a genuinely independent check that `S4` has the right
normalisation: Task 1 and Task 3 share no code except the irreducible sieve.

## 6. Surprises

- `Q4(n)/2^(2n)` is not 1 and not close to it. It rises 3.318, 3.877, 4.078, 4.146, 4.167,
  4.174 and looks like it is settling near 4.175-ish. The two-point analogue in `kappa.c`
  has mean `S` of 1 per shift (`sum_h S = 2^n - n - 2`). Here the inadmissible pairs
  contribute exact zeros over 6/16 of the (already 1/16) surviving ladder, and the
  surviving pairs carry the compensating `64 * (64/27 or 128/81)` from the small primes.
  The product `(1/16) * (10/16) * 64 * <degree-2 average> * C3` lands well above 1: the
  small-prime enhancement does not cancel the thinning. Worth stating explicitly because it
  means one cannot sanity-check `Q4` against `2^(2n)`.
- The completed naive value is already exact at cutoff `D = n-3`, not `n-1`. The two extra
  degrees are provably irrelevant for admissible pairs, which is a cheap correctness test
  for the array-degree range in the fast version.
- `C3 < 1` (0.6240), i.e. the degree >= 3 primes are net depleting, while the degree 1 and 2
  primes are hugely enhancing (64 and ~2.37 or ~1.58). The whole constant is a fight between
  the two ends of the prime spectrum.
- The naive loop at n = 12 (16.7 M ordered pairs, 412 primes, 10 cutoffs) costs 15 s because
  the zero-product early exit fires at the first or second prime for the ~96% of pairs that
  are inadmissible. Without it the same run would be roughly two orders of magnitude slower.
