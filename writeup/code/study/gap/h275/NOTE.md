# h275 — proving the F_q[t] bent identity (sections 239, 305) → section 319

**Task.** Prove the identity `|S_1(Y)| = q^{n/2}` for every `Y` at the top of the band, odd `q`
— equivalently that `theta_n(b) = c_{n+1}(b)`, the `(n+1)`-th coefficient of `1/B(s)`, is a bent
function of `(b_1..b_n)` — or say exactly which step blocks each route.

**Result: PROVED.** Theorem B in `SECTION.md`, with the Walsh transform in closed form, not
just its modulus. The proof is elementary and runs in one pass; it needs neither the Weil
representation (route 2), nor balancedness of all `q^n - 1` derivatives, nor an induction on
a family (which section 305 correctly showed is impossible).

## The idea, in one paragraph

Section 305 used the **last** coordinate only: `theta(b_1..b_n + λ) = theta(b) + 2λb_1`, which
after one Walsh step forces `b_1 = y_n/2` and reduces `n` to `n-2`. It then needed the reduced
function to be a smaller member of the same family, and it is not (its degree grows like
`⌊n/2⌋`), so the induction died. But the same delta is available at **every** top-half
coordinate at once. Writing `c_{n+1}` as a sum over ordered compositions of `n+1` (Lemma 1),
two factors `b_j b_{j'}` with `2j, 2j' > n+1` would already overshoot `n+1`, so the top-half
variables occur **only linearly and never together** (Lemma 2). Their coefficients are
triangular — `A_{n+1-k} = 2b_k + P_k(b_1..b_{k-1})` (Lemma 3) — because a monomial containing
`b_{n+1-k}` has its remaining parts summing to exactly `k`. So summing over `b_n, b_{n-1}, ...`
in that order yields `m = ⌊n/2⌋` deltas that determine `b_1, ..., b_m` successively and
uniquely, each contributing a factor `q`. For even `n` nothing is left: `|W| = q^{n/2}`. For odd
`n` the self-paired middle coordinate survives with coefficient exactly 1 on its square
(Lemma 4), giving a Gauss sum of modulus `sqrt q`. Both uses of `char ≠ 2` are essential.

## Which route closed it

Route 1 (stationary phase / the quadratic part) is what closed it, but not in the form the
brief proposed. The brief asked whether `theta` = (anti-diagonal quadratic form) + (something
not affecting `|W|`); that decomposition does **not** hold — the remainder is genuinely
higher-degree and does affect `W` pointwise. What is true is weaker and sufficient: `theta`
is *linear in the top half of the variables*, which is exactly the structure the anti-diagonal
form `sum_{i+j=n+1} b_i b_j` has, and it survives the higher-degree corrections because those
corrections only add terms in the **low** variables (Lemma 2 again). So the proof is "the
quadratic part dictates the shape of the character sum even though theta is not quadratic".
Route 2 (Weil/metaplectic) was not needed and was not pursued beyond noting this. Route 3
(partial transport) is essentially what the cascade is, made explicit and iterated.

## Files

- `field.py` — exact `F_q` (`q = p^e`) as numpy tables (add/sub/mul), absolute trace, `1/2`.
  Irreducible polynomial found by trial division; `q = 9` uses `x^2+1`, `q = 25` uses `x^2+x+1`.
- `cascade.py` → `cascade.json` — symbolic verification of Lemmas 2, 3, 4 (clauses P1–P3) for
  `n ≤ 10`, over `Z` (the structure is characteristic-free).
- `walsh.py` → `walsh_main.json` — brute-force exact Walsh transform as a canonical element of
  `Z[ω_p]` (integer count vectors; `|W|^2` checked to be a rational integer before comparison),
  and `walsh_cascade`, the predicted value from the triangular solve. Clauses P4, P5.
- `char2.py` → `char2_gauss.json` — characteristic-2 spectrum (P6) and the explicit
  `W = q^m ψ(d) g` form (P8).
- `heldout.py` → `heldout.json` — P7, run only after `VERDICT_BEFORE_HELDOUT.txt` was written.
- `char2x.py` → `char2x.json` — unregistered extra: `A_n = 2b_1 ≡ 0 (mod 2)`, so `theta` loses
  `b_n` entirely in characteristic 2.

## Clauses

All eight held; none failed. P1 0/8, P2 0/25, P3 0/4, P4 0 failures at every `y` over ten
`(q,n)`, P5 `|W|^2 = q^n` a single value everywhere, P6 two distinct `|W|^2` values at all five
characteristic-2 cases, P8 0 failures at five odd `n`, P7 (held out) 0 failures at `(9,5)` on
200 random `y` and `(11,3)` exhaustively.

Registration discipline followed per section 305's own lesson: the held-out pairs `(9,5)` and
`(11,3)` appear nowhere in the main batch, and the verdict was written and hashed first.

## Honest limits

- The closed form for `W(y)` is proved and verified, but `b^*`, `λ` and `μ` are given by the
  triangular solve rather than in closed form in `y`; no attempt was made to evaluate them.
- `P_k` for `k ≥ 3` was not written down in general (only verified to depend on `b_1..b_{k-1}`);
  the proof does not need it.
- Nothing here bears on the prime gap, and none is claimed. Section 239 records that the
  `Z`-analogue of the identity is false, and the mechanism found here says why one should
  expect that: the rigidity is a property of truncated reciprocals in `F_q[s]`.
