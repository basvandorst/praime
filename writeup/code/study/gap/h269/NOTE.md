# h269 — Idea 47: targeted prior-art sweep for ideas 17–22

Registered 16:15 UTC 27 Dec 2026 (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`) before any
search. Six items, one table, primary sources where obtainable.

## Provenance status of each source

| source | how read | status |
|---|---|---|
| Li, arXiv 2609.29949 | **PDF fetched, text extracted, now `references/Li_2609.29949.pdf/.txt`** | **primary, verified in this repo** |
| Hiary, arXiv 0711.5002 | ar5iv HTML, Sections 1–3 verbatim, 4–6 summary | primary for Thm 1.1, partial |
| Brown, arXiv 2507.11666 | arXiv HTML, ~80 % verbatim | primary for defs + Thm 5 |
| Sladkey, arXiv 1206.3369 | abstract + Li's verbatim description of it | secondary |
| Coppersmith / Howgrave-Graham | UCSD lecture notes + Bernstein survey table | **secondary only** |
| Shanks / Hafner–McCurley | survey/intro paragraphs of three arXiv papers | **secondary only** |
| Barvinok extensions | search, nothing found for curved regions | negative result |

Two entries are secondary (items 4 and 5). I did not reach Coppersmith's Eurocrypt 1996 paper,
Howgrave-Graham 1997, or Shanks 1969 themselves; the exponents below are corroborated by two
independent secondary sources each but are **not** cleared to primary standard. Flagged, not hidden.

## 1. The degree-d ladder (section 285) — **partially pre-empted, and the provenance hole is closed**

Li's paper is now in `references/`. Everything in this item is verbatim from
`references/Li_2609.29949.txt`.

- Authorship and claim confirmed: **Darren Li**, single author, Qiuzhen College, Tsinghua
  University, arXiv:2609.29949v1 [math.NT] 24 Sep 2026.
- Theorem 1: "There is an unconditional randomized algorithm which, for every positive integer N,
  returns D(N) exactly and terminates with probability one in space O(N^{9/28+o(1)}) and expected
  time O(N^{9/28+o(1)})", in bits of storage and bit operations.
- Method, verbatim from the abstract: "relying instead on Voronoï summation and accelerating the
  evaluation of the resulting exponential sum". No lattice reduction, no Coppersmith.
- **The degree-1 prior art is explicit**: "The first N^{1/3+o(1)}-time algorithm to compute D(N) is
  due to D.H.J. Polymath [5, Section 2.1]; Sladkey [6] gives a distinct O(N^{1/3})-time,
  O(log n)-space algorithm. Both algorithms obtain their speedup by replacing column-by-column
  summation with **local rational-linear approximations to the hyperbola**".
- **A degree ladder exists in print, with its own threshold lemma**: "Lemma 9 shows that **degree
  three forces too many blocks to improve on 1/3; degree four is sufficient** for the algorithm
  below. For R = 4 the unrestricted table has K^10 entries." The final restricted table is
  K·K^2·K^3·K^3 = **K^9**, "matching the M/K = N^{9/28} block queries"; "This saving in the fourth
  coordinate is the refinement that gives the final exponent." Balance H = N^{9/28}, M = N^{5/14},
  K = N^{1/28}.
- Factoring, verbatim: "The only randomization is in their Lenstra-Pomerance factorization [4]";
  Theorem 1 adds "The randomization is isolated to the factorization of N^{9/28+o(1)} integers: if
  their divisor counts are supplied, the remaining computation is deterministic." The integers are
  those with |n − N| ≤ H, H = N^{9/28+o(1)}.
- On determinisation: "reducing 1/3 to 9/28 would suffice to replace Lenstra-Pomerance and make our
  algorithm deterministic. This appears to be immensely difficult; we have made no progress on this
  problem."
- On lower bounds: "Although this does not give a computational lower bound for D(N), it suggests
  that improving on the exponent 1/3 requires a mechanism beyond a straightforward local
  piecewise-linear resolution of the hyperbola." It cites Alcántara–Blanco–Criado–Santos
  (arXiv 2501.19193) for "an Ω(N^{1/3}) lower bound on the size of the convex hull of the lattice
  points above the hyperbola" and Balog–Bárány (arXiv 2602.06897) for the strip
  N ≤ xy ≤ N + 2N^{1/3}.
- AI disclosure, verbatim: "The core contribution is due to LLMs. We simplified the resulting proof."
- **Hiary is not cited anywhere in the paper.** Nor is Richards.

What this does to us. Our degree-*d* **architecture** is not new as an idea: a published algorithm
raises the phase polynomial's degree to 4, has a lemma saying degree 3 is insufficient and degree 4
sufficient, and pays for it with a table of size K^9. What is *not* pre-empted is our **primitive**:
Li approximates the phase of an exponential sum on the Voronoï-dual side by a degree-4 polynomial
and reads block sums from precomputed moment tables; he never evaluates an exact
`sum_{t<=N} floor(P(t))` for deg P ≥ 2 on the primal side. The two architectures are dual to each
other, and the direction of the degree increase is opposite in kind: ours raises the degree of the
*piece of the hyperbola*, his the degree of the *phase of its dual*. Section 285 must cite him; its
claim to the primitive survives.

A second, sharper consequence: **Li's own degree ladder terminates at 4, not at lnY/lnlnY.** Section
298's (H1)/(H2) ask for uniformity to degree ≍ lnY/lnlnY; the one published instance of a degree
ladder stops at a fixed small degree and pays K^9 in table size for it, which is evidence about how
the cost of a degree-d primitive actually scales — the table is the primitive, and it is exponential
in the degree.

## 2. Hiary's theta algorithm (section 286) — **our claim is cleared, verbatim**

Theorem 1.1 of arXiv 0711.5002, for F(K,j;a,b) = K^{-j} sum_{k=0}^{K} k^j e(ak + bk^2): there are
absolute constants such that for 0 < ε < e^{-1}, integer K > 0, integer j ≥ 0 and **real** a, b in
[0,1), with ν = (j+1)log(K/ε), the sum "can be computed to within ±A1 ν^{κ1} ε using ≤ A2 ν^{κ2}
arithmetic operations" on numbers of ≤ A3 ν^2 bits.

- **Approximate, not exact.** Absolute error, linear in ε. I found no claim of exact evaluation of a
  quadratic exponential sum or any floor sum anywhere in the paper. The "exact identities"
  (eq. 1.14) are symmetries F(K,j;a,b) = F(K,j;a±1/2,b±1/2), not evaluation methods. Section 286's
  load-bearing distinction — ε-accurate, not exact — is **confirmed from the source**.
- **Quadratic phases only.** The paper calls the quadratic case "the first non-trivial example"; no
  cubic treatment appears. Idea 47's phrase "his cubic-sum work" points to a *different* paper, not
  this one, and nothing in our sections rests on a cubic claim.
- Practicality caveat worth recording: the exponents κ1, κ2 are not computed, and the paper remarks
  they "probably can be taken around 33".
- The paper does **not** mention the divisor summatory function or lattice points under a hyperbola;
  it lists "lattice-point problems" and points close to a curve (Huxley) only as motivation. So
  applying it as our per-piece engine was our own step, and section 286's negative verdict on that
  step is ours.

## 3. Quadratic floor sums and higher Dedekind sums (section 287) — **cleared, with a sharper statement**

The closest live candidate, Brown (arXiv 2507.11666, 15 Jul 2025, single author, 13 pp.), defines

    S_r(n,m) := sum_{k=1}^{n-1} floor(km/n)^r

— a **power of the floor of a linear argument**, type (A). Our object is the **floor of a quadratic
polynomial**, type (B). These are different objects and the paper contains no type (B) result: no
reciprocity, closed form or algorithm for `sum_{t<q} floor(t^2/q)` or `sum_{t<=N} floor(alpha t^2)`.
Its Theorem 5 is `a S_2(a,b) + b S_2(b,a) = (1/6)(a-1)(2a-1)(b-1)(2b-1)`, and its mechanism is a
residue sum W_b(a) = sum_k k(ak mod b) with a Euclidean closed form (eq. 22) and
W_a(b) = a^2(s(b,a) + (a-1)/4).

The sweep also found the degree-1 primitive to be folklore: `sum floor((ai+b)/c)` in O(log n) by
Euclidean reduction is standard (ACL-style `floor_sum`), with published extensions to
`sum x^k floor((ax+b)/m)` via Faulhaber and to sums of *squared* floors.

**The sharpened statement, which is the item's real yield:** the literature extends the Euclidean
floor sum in the **weight** direction — higher powers of the floor, polynomial weights x^k, Dedekind
and higher-dimensional Dedekind sums — and **never in the degree-of-argument direction**. Every
generalisation found keeps the argument of the floor linear. Section 287's involution for the
quadratic-argument sum is therefore not pre-empted, and the reason the literature is silent is
visible: a linear argument is what makes the Euclidean descent available, which is exactly section
287's own finding that the quadratic reciprocity is an involution rather than a recursion.

## 4. Coppersmith / Howgrave-Graham (section 288) — **exponent corroborated, secondary sources only**

Howgrave-Graham's theorem as stated in UCSD CSE207B lecture notes: for a degree-d polynomial f and
integer N one finds roots r modulo divisors B of N with |B| > N^β provided |r| < N^{β²/d}, in
polynomial time; at f(x) = a + x, d = 1, β = 1/2 this gives |r| < N^{1/4}. Bernstein's survey table
lists "divisors, in an interval, of n" as solved by Coppersmith (1996), simplified by
Howgrave-Graham (1997). Howgrave-Graham–Nagaraj give the threshold α > 1/4 for divisors in residue
classes.

So section 288's recalled exponent **N^{1/4}** is right, and with it item 5's identity
`d/(2(d+1)) = 1/4 iff d = 1` — the lattice range is exactly the degree-1 Farey cell. Not cleared to
primary standard: I did not read Coppersmith 1996 or Howgrave-Graham 1997 themselves.

## 5. Shanks / Hafner–McCurley (section 289) — **our quote is correct**

Two independent secondary sources give Shanks' baby-step giant-step as O(|D|^{1/4+ε})
unconditionally and O(|D|^{1/5+ε}) under GRH, with one noting the 1/4 applies to the class *group
structure* and 1/5 to the class *number* under GRH. Hafner–McCurley (1989) is the first
subexponential class-group algorithm for imaginary quadratic fields, heuristic and GRH-conditional,
L_{|Δ|}[1/2, √2]; one paper reports the constant as √2 and another gives 3/√8 under a further
hypothesis, so **the constant is analysis-dependent** — worth noting, though nothing of ours uses it.

Section 289 item 4 and section 285 item 3 quote these correctly. The q^{1/4+ε} break-even claim
stands: the best known cost for the primitive sits exactly *on* the ladder's break-even exponent.

## 6. Barvinok beyond polytopes (section 290) — **nothing in print for curved regions**

Barvinok's algorithm is for rational polyhedra in fixed dimension. The extensions found are to
non-simplicial cones (Köppe's irrational primal decomposition, arXiv math/0603308), to projections
and quasi-polynomials, and to short rational generating functions — all still polyhedral. Nothing
counts lattice points in a region bounded by a conic or hyperbola in polylog time. Section 290's
recalled limitation is correct, and the negative is now searched rather than assumed.

## Scoring my registered expectations

Five of six as expected; **E1 held in letter and was wrong in spirit**, which I record as a miss.
I predicted "NO published degree-d (d ≥ 2) ladder with a polynomial floor-sum primitive". Strictly
true — Li has no polynomial floor-sum primitive. But I did not anticipate a published degree ladder
of any kind, and Li has one, complete with a "degree 3 insufficient, degree 4 sufficient" threshold
lemma and an explicit table-size price. Calling E1 a hit would be the kind of self-scoring this
project has been burnt by. E2, E3, E4, E5, E6 confirmed. E7 (at least one expectation wrong) held.
E8 held: Li's paper is in `references/`.

## What is owed after this sweep

- Items 4 and 5 are secondary-source only; Coppersmith 1996, Howgrave-Graham 1997 and Shanks 1969
  remain unread. Our exponents are corroborated twice each but not primary-verified.
- Hiary Sections 4–6 and Li Section 5 (table construction) and Lemma 9 were not read verbatim; the
  degree-3/degree-4 threshold is quoted from Li's own summary sentence, not from Lemma 9's proof.
- Brown's final ~20 % was not read verbatim.
- Idea 47's own attribution "Richards" appears to be a mix-up for **Sladkey**: no n^{1/3} divisor
  algorithm attributable to a Richards was found, and Li's reference list contains no such name.
