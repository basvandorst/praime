# The relation-collection study: SIZE × SIEVEABILITY and the L[1/3] wall (rounds 15–20)

**In short.** We built our own self-initializing quadratic sieve and used it to map, from first
principles, *why* classical integer factoring is stuck at L[1/3]. The organizing idea is a lens:
the factoring exponent is set by **candidate-count vs value-size under a sieveability constraint**.
A cost model built from this lens recovers QS → L[1/2] and NFS → L[1/3] numerically (right constant,
right optimal degree). Within the whole class of sieveable-polynomial relation sources, L[1/3] is the
floor. Large primes (1LP, 2LP cycles) and an explicit "split-the-prime" descent all give large
*constant* speedups — the best lever is passive 2LP cycles — but none bends the exponent. We did not
beat L[1/3]; nothing classical does. The deliverable is a precise statement of what a breakthrough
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
| CFRAC / near-squares | CF of √N | *smaller* than √N | **no** (recurrence, no closed-form root) | 0.50 → ½ (unsieveability = constant) |
| **NFS** (degree-`d` optimized) | number-field norm | sub-√N | yes | **0.34 → ⅓** (constant 1.82 vs (64/9)^⅓=1.92; optimal `d` grows 5→30 with N) |

Our SIQS ([siqs.py](siqs.py), [rc16b_fast.py](rc16b_fast.py)) factors 40–104-bit semiprimes, verified;
its yield is Dickman-governed and its time is subexponential (sub-N^{1/4}), crossing Brent rho around
~106-110 bit in pure Python. See [measure.py](measure.py), [crossover.py](crossover.py).

**Key correction (RC16c, honestly recorded):** near-square values are *smaller and smoother* than QS
values — on size alone they beat QS. They lose only on sieveability (their defining recurrence has no
closed-form root, so `p | V` is not periodic). This is why CFRAC lost to QS historically, and why the
exponent is governed by SIZE **and** SIEVEABILITY jointly, not size alone.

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

## The frontier, stated precisely

Beating L[1/3] classically ⟺ a **sieveable** family whose smoothness-targets **do not grow** with the
candidate count. The two known ways to get small values are mutually exclusive with this:

- **algebraic norms** (NFS) are sieveable but grow as `E^d` over a region of `E` candidates → L[1/3];
- **search families** (near-squares, CFRAC) keep values small and non-growing but are unsieveable.

No integer family is known that is both. This is exactly the integer analog of the Frobenius descent
`x ↦ x^q` that makes small-characteristic discrete log quasi-polynomial — and ℤ has no such small
automorphism. **Shor** realizes the non-growing-sieveable family via quantum superposition (period
finding evaluates all candidates at once), the one place the coupling is broken.

## Status

`open`. No record beaten, no exponent improved — the honest state of a famous open problem. What the
study produces is a precise, quantified map: the lens, the recovery of L[1/2]/L[1/3], the proof-in-model
that L[1/3] is the floor of the realizable sieveable-polynomial class, a working fast SIQS, and the exact
property a breakthrough must supply. Full derivations, pre-registrations, and verdicts (rounds 1–20) are
in [LAB.md](LAB.md).
