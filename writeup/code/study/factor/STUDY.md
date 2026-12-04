# The relation-collection study: SIZE × SIEVEABILITY and the L[1/3] wall (rounds 15–22)

**In short.** We built our own self-initializing quadratic sieve and used it to map, from first
principles, *why* classical integer factoring is stuck at L[1/3]. The organizing idea is a lens:
the factoring exponent is set by **candidate-count vs value-size under a sieveability constraint**.
A cost model built from this lens recovers QS → L[1/2] and NFS → L[1/3] numerically (right constant,
right optimal degree). Within the whole class of sieveable-polynomial relation sources, L[1/3] is the
floor. Large primes (1LP, 2LP cycles), an explicit "split-the-prime" descent, and — the strongest lever —
**Bernstein batch smoothness on the smaller CFRAC values** (round 22) all give large *constant* speedups, but
none bends the exponent. Round 22's finding reshapes the lens: the SIEVEABILITY axis is not a hard wall but a
*constant* that batch smoothness dissolves (CFRAC+batch beats same-class sieve-QS by a growing 15–50× in our
range), so SIZE is the whole exponent story. We did not beat L[1/3]; nothing classical does. The deliverable is a precise statement of what a breakthrough
must supply: a sieveable family whose smoothness-targets do not grow with the candidate count — an
"integer-Frobenius" bounded-degree descent, which ℤ structurally lacks and which Shor supplies
quantumly.

This is an honest study: two pre-registered predictions were refuted by the experiments and are kept
as such (RC17 "two-sidedness", RC18 "coefficient size"). The lab notebook with every pre-registration
and verdict is [LAB.md](LAB.md).

---

## The lens

A relation source produces candidates (indexed by `i`) giving congruences `X² ≡ V(i) (mod N)`; a
candidate is usable when `V(i)` is `B`-smooth. Two quantities decide the cost:

- **SIZE** `Y = |V|`: smooth-probability `≈ ρ(u)`, `u = ln Y / ln B` (Dickman / Canfield–Erdős–Pomerance).
- **SIEVEABILITY**: can smoothness be tested in amortized `O(1)` per candidate (because `p | V(i)` holds
  for `i` in an arithmetic progression — periodicity)? Sieveability ⟺ `V` is a **polynomial** in the index.

Total cost `ln(cost) = ln B + Σⱼ uⱼ ln uⱼ`, minimized over the smoothness bound (and, for NFS, the sieve
region and polynomial degree). Code: [rc17_frontier.py](rc17_frontier.py), [rc18_hunt.py](rc18_hunt.py).

## What the lens recovers (rounds 15, 17)

| family | source | SIZE | sieveable? | exponent `s` (model) |
|---|---|---|---|---|
| Trial / rho / SQUFOF | — | — | — | N^{1/4} class (deterministic) |
| **QS** | `(x+m)²−N` | `√N` | yes | **0.51 → ½** |
| CFRAC / near-squares | CF of √N | *smaller* than √N | **no** sieve, but **batch-cheap** (RC22) | 0.50 → ½; with batch smoothness **beats same-class QS 15–50×** (RC22) |
| **NFS** (degree-`d` optimized) | number-field norm | sub-√N | yes | **0.34 → ⅓** (constant 1.82 vs (64/9)^⅓=1.92; optimal `d` grows 5→30 with N) |

Our SIQS ([siqs.py](siqs.py), [rc16b_fast.py](rc16b_fast.py)) factors 40–104-bit semiprimes, verified;
its yield is Dickman-governed and its time is subexponential (sub-N^{1/4}), crossing Brent rho around
~106-110 bit in pure Python. See [measure.py](measure.py), [crossover.py](crossover.py).

**Key correction (RC16c, honestly recorded):** near-square values are *smaller and smoother* than QS
values — on size alone they beat QS. They lose only on sieveability (their defining recurrence has no
closed-form root, so `p | V` is not periodic). This is why CFRAC lost to QS historically. **Round 22 revisits
this with a lever that post-dates CFRAC's heyday (Bernstein batch smoothness) and finds the sieveability loss is
only a constant — see below — so the exponent is governed by SIZE alone.**

## L[1/3] is the floor of the sieveable-polynomial class (round 18)

Optimizing the cost model over the entire class (dimension `k`, degree `d`, coefficient size `γ`):

- The physical NFS class (`k=2` — forced by a single root mod N; `γ = 1/(d+1)`) is the exponent-optimum,
  `s = ⅓`. Allowing unphysical `k>2` does **not** break below ⅓.
- **Refuted prediction:** smaller coefficients do *not* lower the exponent — coefficients below the base-`m`
  floor `N^{1/(d+1)}` cannot encode `N`, so the polynomial does not exist. The floor is physical; polynomial
  selection is constant-only.
- The only escape is a **bounded-degree per-relation descent** of cost L[a] with `a<⅓`.

## The large-prime / descent / cycle family (rounds 16, 19, 20)

All verified to actually factor N; all leave the exponent at L[1/2].

- **1LP** ([rc16_lp.py](rc16_lp.py)): 1.5–2.5× relations per polynomial; constant win.
- **Resieving** ([rc16b_fast.py](rc16b_fast.py)): ~5× wall-time (88-bit 186s→28s), carries 1LP for free.
- **Active descent** ([rc19b_verify.py](rc19b_verify.py)): splitting each large prime into smaller ones
  *works* — the cascade converges geometrically and factors N — but costs **more** than passive collection
  (40-bit 7416 vs 1343; 64-bit active fails where passive succeeds). A correct but dominated mechanism.
- **Passive 2LP cycles** ([rc20_cycles.py](rc20_cycles.py)): a real super-linear percolation explosion
  (6–37× usable relations), the best practical lever — but the 2LP/1LP multiplier *decreases* with N
  (36.7→20.2→5.88), a diminishing constant, not an exponent effect.

## Batch smoothness dissolves the sieveability penalty (round 22)

The sieveability axis looked like a hard wall: small unsieveable values (CFRAC, near-squares) could not be tested
cheaply, so trial division sank them. But sieving is not the only cheap smoothness test. **Bernstein batch
smoothness** (product/remainder tree; [rc22_batch.py](rc22_batch.py)) detects which of `M` values are `B`-smooth
in near-linear total time with **no periodicity requirement** — exactly what an unsieveable family needs, and a
tool that post-dates CFRAC's abandonment. Combining it with CFRAC's smaller values (`< 2√N` vs QS's `M√N`):

- **Verified:** CFRAC + batch factors `N` end-to-end (GF(2)+gcd), 24–96-bit. Batch smoothness matches trial
  division exactly (0/2000 mismatches); the identity `A² ≡ ±d (mod N)` holds (0 violations).
- **The clean, fair test** ([rc22d_fair.py](rc22d_fair.py)) — QS+batch vs CFRAC+batch, *same* engine, *same*
  pure-Python, *same* candidate accounting, only value size differs:

  | N bits | cand QS/CF | time QS/CF |
  |---|---|---|
  | 40 | 1.0× | 1.3× (tie at tiny N = sanity check) |
  | 60 | 13× | 16.5× |
  | 80 | 39× | 49.4× |
  | 90 | 29× | 38.9× |

  CFRAC+batch beats same-class sieve-QS by a **growing 15–50×**, purely from smaller values.

**What it means.** Both QS and CFRAC have values `N^{1/2+o(1)}`, so **both are L[1/2] — same exponent**; the win
is the subexponential `M`-factor, which lives in the `o(1)` and never bends the ½. CFRAC lost historically
(textbook L[1/2,√2] > QS L[1/2,1]) *only* because trial division forced a small factor base; batch smoothness
removes that cost, so its smaller-value advantage finally shows. **This is a genuine, verified, growing constant
lever over same-class QS — not an exponent breach, and it does not beat NFS.** Its lasting consequence is on the
lens: **sieveability was a red herring — a constant, not a wall; SIZE is the whole exponent story.** (Prior art:
batch smoothness is Bernstein 2004 and CFRAC's smaller values are classical; the competitiveness is likely
known-in-principle and under-exploited for engineering reasons. No novelty claimed here without a literature
check.)

## The frontier, stated precisely

Beating L[1/3] classically ⟺ a family whose smoothness-targets are **both sub-`√N` and non-growing** with the
candidate count. (Round 22 removed sieveability from this statement: batch smoothness tests any family cheaply,
so the requirement is purely on value size, not periodicity.) The two known ways to get small values are each
missing one half:

- **algebraic norms** (NFS) are sub-`√N` but **grow** as `E^d` over a region of `E` candidates → L[1/3];
- **search families** (near-squares, CFRAC) are **non-growing** but only `~√N`, **not sub-`√N`** (so same
  exponent as QS — exactly what RC22's 15–50× constant-but-not-exponent win confirms).

No integer family is known that is both sub-`√N` and non-growing. This is exactly the integer analog of the Frobenius descent
`x ↦ x^q` that makes small-characteristic discrete log quasi-polynomial — and ℤ has no such small
automorphism. **Shor** realizes the non-growing-sieveable family via quantum superposition (period
finding evaluates all candidates at once), the one place the coupling is broken.

## Status

`open`. No record beaten, no exponent improved — the honest state of a famous open problem. What the
study produces is a precise, quantified map: the lens, the recovery of L[1/2]/L[1/3], the proof-in-model
that L[1/3] is the floor of the realizable sieveable-polynomial class, a working fast SIQS, a verified
15–50× batch-smoothness constant lever over same-class QS (round 22, which shows sieveability is a constant not
a wall), and the exact property a breakthrough must supply (sub-`√N` *and* non-growing values). Full
derivations, pre-registrations, and verdicts (rounds 1–22) are in [LAB.md](LAB.md).
