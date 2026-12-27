# h261: idea 38, the F_q[t] test bed (27 Dec 2026, 12:52-14:0x UTC)

Brief: prove or disprove idea 38 — that a lower bound for a lex-next-irreducible procedure
may be provable in F_q[t] because "the count is a polynomial function of the coefficients",
with section 239's bent identity as the hint. Four items: state the problem; the short-interval
count at fixed q; attempt the lower bound; test the hint.

Files: `bent.py` (F_q tables, theta, exact Walsh transform as integer count vectors in Z[omega_p]),
`shape.py` (symbolic structure of theta over Z), `deriv.py` (derivative balancedness, restricted
bentness), `cocycle.py` (the functional equation), `count.py` (short-interval count as a reduced
polynomial over F_q). PREDICTION.txt registered before every run
(sha256 138e6f9d...3b70); VERDICT_BEFORE_HELDOUT.txt fixed before the held-out runs.

## 1. The lex-gap problem, stated — and the rule is what makes it hard

Order the q^n monic polynomials of degree n over F_q lexicographically by coefficient vector
(a_{n-1}, ..., a_0). "Next irreducible after f" = the lex-least irreducible g > f. Input: the
coefficients of f, i.e. n log_2 q bits. Cost model: **bit operations**, equivalently arithmetic
on O(log q)-bit words with longer operands charged their length — the model a sibling fork
settled for Z in section 297; field operations in F_q are NOT the right unit, since an algorithm
is free to branch on the encoding (this matters in item 3).

**The problem is in polylog by scanning, so no unconditional lower bound above polylog exists.**
Irreducibility of one degree-n polynomial over F_q is decided in poly(n, log q) (Rabin/Ben-Or;
recall), and the density of irreducibles is 1/n, so testing candidates in lex order finds the
next irreducible in (lex gap) * poly(n, log q) — polylog in the size q^n of the space, as soon
as the gap is poly(n). This is the exact analogue of Z, where scanning with AKS also costs
poly(log p). **So in both worlds the difficulty is created entirely by the project's rule (no
sieve, no primality/irreducibility test on the candidates), not by the problem.** Any F_q[t]
lower bound must therefore be *relative to the rule* — a lower bound for methods that determine
the gap by counting rather than by testing. Idea 38's stated goal, "the first lower bound for a
lex-next-irreducible procedure", is unachievable as literally phrased.

## 2. The short-interval count at fixed q (recall, marked)

I(f;h) = {g monic, deg n : deg(g-f) <= h}, size q^{h+1}, is the F_q[t] short interval. What is
known splits by limit:
* **Large q, fixed n, h**: asymptotics and Gaussian fluctuations are theorems — Keating-Rudnick
  for the variance, Bank-Bary-Soroker-Rosenzweig via the Galois group of an explicit polynomial
  map (both *recall*; `references/` holds only Bourgain-Watt and Li-Yang). These are
  equidistribution statements in the q -> infinity limit.
* **Fixed q, n -> infinity**: nothing of the kind is known; this is the genuine analogue of
  short-interval primes in Z, and idea 38's "as hard as it is in Z, as far as we know" is fair
  **for the asymptotic question**. It is not fair for the *computational* question, which item 1
  settles: counting an interval costs q^{h+1} * poly(n, log q) by testing its members, which at
  the gap scale h = O(log_q n) is polylog.

## 3. The lower bound: the proposal fails for three independent reasons

**(a) "The count is a polynomial" is vacuous.** Every function F_q^m -> F_q is a polynomial,
uniquely with each variable's degree <= q-1. So the hypothesis carries no information. What
would carry information is *low degree* or *sparsity*, and the measurement (`count.py`) is
against it on degree: for pi(f;h) mod p as a reduced polynomial in the m = n-h-1 free top
coefficients,

| (q,n,h) | m | degree / max | monomials / q^m | counts |
|---|---|---|---|---|
| (3,4,0) | 3 | 4 / 6 | 8 / 27 | 0-1 |
| (3,5,0) | 4 | 7 / 8 | 27 / 81 | 0-2 |
| (3,5,1) | 3 | 5 / 6 | 11 / 27 | 0-3 |
| (3,6,1) | 4 | **8 / 8** | 31 / 81 | 0-3 |
| (5,3,0) | 2 | 6 / 8 | 5 / 25 | 0-2 |
| (5,4,1) | 2 | 4 / 8 | 4 / 25 | 5-7 |
| (5,5,1) held out | 3 | **12 / 12** | 10 / 125 | 3-7 |

Degree is 50-100 % of the maximum and **exactly maximal in two cases, including the held-out
one**. Near-maximal degree is the worst case for the one general technique that applies:
Strassen's degree bound gives circuit size >= log_2(deg), i.e. O(log(n q)) here — useless by an
exponential margin. Baur-Strassen gives Omega(n log n) for explicit polynomials: still
polynomial, where superpolynomial is needed (all recall).

**(b) The measured sparsity runs the wrong way for idea 38.** Monomial counts are 4-31, i.e.
8-41 % density, and a polynomial with M monomials of degree D has a depth-2 circuit of size
O(MD). At these sizes the counting function is *easy*, not hard. n <= 6 is far too small to
extrapolate and I do not claim a law; but the data gives no sign of the hardness the idea hopes
for.

**(c) Model mismatch, which is decisive.** An F_q-arithmetic-circuit lower bound would not bound
a lex-next-irreducible *procedure*: by item 1 the procedure works on the bit encoding, may
branch and compare (operations no arithmetic circuit models), and needs only a *decision*, not
the count (the point of idea 37). The strongest finite-field technique that does give
exponential bounds — Grigoriev-Karpinski / Grigoriev-Razborov for **depth-3** circuits over a
fixed F_q (recall) — is restricted to depth 3 and says nothing about a branching procedure.
Note this is the same lesson as section 292 for Z: depth is the wrong parameter, and a model
general enough to contain the real algorithm is general enough to be universal.

## 4. The hint: the bent identity, confirmed, extended, and reformulated

Section 239: theta(b) = [s^{n+1}](1/B), B = 1 + b_1 s + ... + b_n s^n, is bent on F_q^n for odd
prime q (equivalently |S_1(Y)| = q^{n/2} for every Y of degree 2n at the top of the band).
Verified here in exact integer arithmetic — character sums carried as integer count vectors in
Z[omega_p], so no floats enter — reproducing p = 3,5,7 and adding:

* **Bentness holds for odd PRIME POWERS** (new; h196 tested prime q only): q = 9 (n <= 4) and
  q = 25 (n <= 3) give |W(y)|^2 = q^n at *every* y, exactly. Held out: (3,7) and (5,5), both
  exact. Characteristic 2 fails (q = 2, 4: |W|^2 ranges over [0, 16] and [0, 256]). So the
  phenomenon is about odd **characteristic**, not prime fields.
* **theta is the inversion defect of the canonical section** (new reformulation). With
  U = 1 + sF_q[[s]], G_n = U/U_{n+1} and sigma the degree-<=n polynomial section,
  sigma(b)^{-1} = sigma(b^{-1})(1 + theta(b)s^{n+1} + ...). Since sigma(a)sigma(b) =
  sigma(ab)(1 + omega(a,b)s^{n+1} + ...) with omega(a,b) = sum_{i+j=n+1} a_i b_j, one gets
  **theta(ab) = theta(a) + theta(b) + omega(a,b) + omega(iota a, iota b)**, iota = inversion
  (derived; verified exactly, 0 failures in 32583 pairs over seven (q,n) including q = 9).
  theta is iota-invariant, and theta(b) = -omega(b, iota b) is the recursion re-read.
* **The quadratic part is exactly the anti-diagonal pairing** (proved, one line): c_j = -b_j +
  (higher order), so the degree-2 part of theta = -sum_{i+j=n+1} b_i(-b_j) = sum_{i+j=n+1} b_i b_j.
  Confirmed symbolically for all n <= 8.
* **The Hessian determinant after fixing b_1 is +-1, independent of beta** and of the remaining
  variables: det = (-1)^{(n-2)(n-3)/2} for n = 3..8 (1, -1, -1, 1, 1, -1) — the determinant of
  the pure anti-diagonal form, unchanged by the beta-dependent entries.

**Where the proof resists, precisely.** Parseval gives sum_y |W(y)|^2 = q^{2n}, so bentness is
*equivalent* to |W| being constant in y; constancy would follow from a group action transporting
the Walsh variable. The functional equation supplies the action, but only the subgroup
U_n/U_{n+1} (last-coordinate translations) acts linearly on the coordinates: there theta(b_1,
..., b_n + lambda) = theta(b) + 2 lambda b_1 exactly, which is the one delta that forces
b_1 = -y_n/2 and reduces n to n-2. For a general group element the cocycle's second term
omega(iota a, iota b) is **nonlinear** in the coordinates (since (iota b)_j has degree j in b),
so the substitution does not move y. And my registered hypothesis P2 — that theta is quadratic
in (b_2..b_n) with b_1 a parameter, which would have closed the induction — is **refuted**: the
degree there is 2, 2, 3, 3, 4, 4 for n = 3..8, growing like floor(n/2). The reduced function is
bent (verified for every beta at seven (q,n)) but is *not* a smaller member of the same family
(degree is an affine invariant), so there is nothing to induct on. **The identity needs either a
Weil-representation argument for the whole unipotent family or a proof that all q^n - 1
directional derivatives are balanced; neither follows from the structure found here.**

## 5. Clauses

Held: P1 (and extended to q = 9, 25), P3 (det +-1, independent of beta — stronger than
registered: it is also independent of the other variables), P4, P5, P7(a) held out at (3,7) and
(5,5), and P6's **degree** clause at every point including the held-out (5,5,1) at maximal 12/12.
Failed: **P2 refuted** — and it was the clause that would have given a proof, so this failure is
against my own hoped-for result, not for it. **P6's density clause failed at every q = 5 case**
(0.200, 0.160, 0.080 against >= 0.25); the degree clause is the load-bearing one and the low
density argues *against* idea 38 (item 3b), so this failure also runs against the idea rather
than against my verdict. **P7(b) is void by my own error**: I registered the held-out count at
(3,5,1) and then ran that same case in the main batch, contaminating it; (5,5,1) was run as a
substitute and is labelled as such, not as a passed held-out clause.

## 6. Owed

The bent identity remains unproved (section 239's status is unchanged; what is new is the
functional equation, the quadratic part, the determinant, and the extension to odd prime powers).
The sparsity reading of item 3(b) rests on n <= 6 and is not a law. Items 2 and 3's literature is
recall throughout; nothing in items 1, 3(a) or 3(c) depends on it.
