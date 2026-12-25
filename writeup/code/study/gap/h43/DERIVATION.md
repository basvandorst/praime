# gapH43: the affine symmetry of F_q[t] windows (fork; scratch only; 12:40-12:52 UTC, 25 Dec 2026)

Setting. $Q = 2^r$, monic sextics $G = x^6 + c_1 x^5 + \dots + c_5 x + c_0$ over $\mathbf F_Q$. A *window* prescribes the
top coefficients and leaves the rest free; the h35 windows prescribe $c_1, \dots, c_5$ and leave $c_0$ free.
The group $\mathrm{AGL}(1, \mathbf F_Q) = \{x \mapsto \lambda x + a\}$, order $Q(Q-1)$, acts by
$G \mapsto G(\lambda x + a)/\lambda^6$. It preserves degree, monicity and the factorisation type, and it maps a
window to a window because the free coefficients are the lowest ones (shifting $x$ only pushes information downward).

## 1. Coefficient rule (proved; checked symbolically on 20 random triples, `orbits.py`, `orbits3.py`)

In characteristic 2, with $n = 6$:

$$c_1 \mapsto c_1/\lambda, \qquad c_2 \mapsto (a^2 + c_1 a + c_2)/\lambda^2, \qquad c_3 \mapsto c_3/\lambda^3 .$$

Proof. $(\lambda x + a)^6 = \lambda^6 x^6 + \lambda^4 a^2 x^4 + \lambda^2 a^4 x^2 + a^6$ (binomial coefficients
$\binom 6 k$ are even for $k = 1, 3, 5$), $c_1(\lambda x + a)^5$ contributes $c_1\lambda^5 x^5 + c_1 \lambda^4 a x^4 + \dots$
($\binom 5 1 = 5$ odd, $\binom 5 2 = 10$ even), $c_2 (\lambda x + a)^4 = c_2 \lambda^4 x^4 + c_2 a^4$, and
$c_3 (\lambda x + a)^3$ has leading term $c_3 \lambda^3 x^3$ with nothing above it. Divide by $\lambda^6$.
The $x^3$ coefficient receives nothing from $x^6, x^5, x^4$ because $\binom 6 3 = 20$, $\binom 5 3 = 10$,
$\binom 4 3 = 4$ are even. $\square$

For $a = 1$, $\lambda = 1$ the full rule on $(c_1, \dots, c_5)$ with $c_1 = 1$ is
$(1, c_2, c_3, c_4, c_5) \mapsto (1, c_2, c_3, c_4 + c_3 + 1, c_5 + c_3 + 1)$
(from $(x+1)^6 = x^6 + x^4 + x^2 + 1$, $(x+1)^5 = x^5 + x^4 + x + 1$, $(x+1)^4 = x^4 + 1$,
$(x+1)^3 = x^3 + x^2 + x + 1$; the $x^4$ coefficient $1 + 1 + c_2 = c_2$ is unchanged, as it must be since
$a^2 + a = 0$ for $a = 1$).

## 2. Orbits on two prescribed coefficients (proved; Burnside and brute force agree at r = 3, 4, 5)

Invariant: $c_1 = 0$, or $c_1 \ne 0$ and $\mathrm{Tr}_{\mathbf F_Q/\mathbf F_2}(c_2/c_1^2) \in \{0, 1\}$.
Reason: $c_2/c_1^2 \mapsto (a^2 + c_1 a + c_2)/c_1^2 = c_2/c_1^2 + (a/c_1)^2 + (a/c_1)$, an Artin-Schreier shift,
which preserves the absolute trace; and $\lambda$ cancels in $c_2/c_1^2$. Transitivity on each class: for $c_1 \ne 0$
take $\lambda = c_1$ to reach $c_1 = 1$, then the Artin-Schreier image $\{a^2 + a\}$ is exactly the trace-0
hyperplane; for $c_1 = 0$ the shift $c_2 \mapsto c_2 + a^2$ is bijective.

**Three orbits for every $r$**, of sizes $Q$, $Q(Q-1)/2$, $Q(Q-1)/2$. Computed: $r = 3, 4, 5$ by orbit
enumeration and by Burnside ($\frac1{|G|}\sum_g |\mathrm{Fix}(g)|$), all give 3 (`orbits_r3.txt`, `orbits_r4.txt`,
`orbits_r5.txt`).

## 3. Orbits on three and on five prescribed coefficients (derived, registered, then computed)

Three coefficients. $c_1 \ne 0$: $\lambda = c_1$ fixes the scale, the stabiliser of the $c_2$-class is
$a \in \{0, 1\}$ and it fixes $c_3$: $2 \cdot Q$ orbits. $c_1 = 0$: $c_2 \to 0$, stabiliser $a = 0$,
$\lambda$ acts on $c_3$ by cubes: $1 + \gcd(3, Q-1)$ orbits. Total

$$\#\text{orbits}(c_1, c_2, c_3) = 2Q + 1 + \gcd(3, Q - 1).$$

Computed: $r = 3$: 18, $r = 4$: 36, $r = 5$ (registered as fresh test): 66. All match (`orbits3.txt`,
`orbits5.txt`).

Five coefficients (the h35 windows). $c_1 \ne 0$: after $\lambda = c_1$ and the choice of the $c_2$-class, the
stabiliser $\{0, 1\}$ acts on $(c_3, c_4, c_5)$ by the involution of section 1, whose fixed points are $c_3 = 1$
($Q^2$ of them): $(Q^3 + Q^2)/2$ orbits per class, $Q^3 + Q^2$ in all. $c_1 = 0$: $c_2 \to 0$, and
$\lambda \in \mathbf F_Q^{\times}$ acts on $(c_3, c_4, c_5)$ with weights $(3, 4, 5)$; $\lambda^4 = 1$ only for
$\lambda = 1$ in characteristic 2, so by Burnside with $g_3 = \gcd(3, Q-1) - 1$, $g_5 = \gcd(5, Q-1) - 1$
(the sets of $\lambda \ne 1$ with $\lambda^3 = 1$ and $\lambda^5 = 1$ are disjoint):

$$\#\text{orbits}(c_1, \dots, c_5) = Q^3 + Q^2 + \frac{Q^3 + (g_3 + g_5)\,Q + (Q - 2 - g_3 - g_5)}{Q - 1}.$$

Values: $r = 2$: 104, $r = 3$: 650, $r = 4$: 4632, $r = 5$: 34850. Computed by generator BFS: 104, 650, 4632
(`orbits5.txt`, `orbits5_r4.txt`). The formula was registered (PREDICTION.txt, sha 18f3f87d..., 12:48:41 UTC);
the hand-evaluated numbers written next to it for $r = 2$ and $r = 4$ (44, 4630) were arithmetic slips of mine,
the script evaluates the registered formula and gets 104 and 4632, which the enumeration confirms.

Consequence for h35's field-of-definition law. Of the $Q^5$ windows only $\approx Q^3$ are distinct up to symmetry,
and a window is affinely equivalent to one over $\mathbf F_2$ only if its orbit meets $\mathbf F_2^5$: at most 32
orbits out of $\approx Q^3$. Spec A ($c_1 = \dots = c_4 = 0$, $c_5 = \zeta$) lies in the $c_1 = 0$ family where
$\lambda$ acts on $c_5$ by fifth powers, so it is equivalent to $(0,0,0,0,1)$ iff $\zeta$ is a fifth power, which
holds for $\zeta$ of order 3 (as h35 found: registered 3/3). Spec C ($1, 0, 0, 0, \zeta$) and spec D
($0, 0, \zeta, 0, 1$) have free orbits (size $Q(Q-1)$: 240, 4032, 65280 at $r = 4, 6, 8$) and none of their images
lies in $\mathbf F_2^5$ (`specC_orbit.txt`, full enumeration). For spec C the rule shows why: an image in
$\mathbf F_2^5$ needs $\lambda = 1$ and $a^2 + a \in \mathbf F_2$, i.e. $a \in \mathbf F_4$, and the enumeration
shows that no $a \in \mathbf F_4$ brings the $x$ coefficient $\zeta + (\dots)$ into $\mathbf F_2$. This is the exact
form of "generic windows never" (section 67).

## 4. The prime-power count on an orbit (proved constant) and its value (derived in part, computed)

Constant on orbits: the action is a bijection of the window onto its image window preserving factorisation types.
Checked anyway at $r = 3, 4, 5$: 13 random windows, 0 mismatches against the orbit representative, for both
$PP$ and $N$ (`orbits_r*.txt`).

Values on the two-coefficient windows (size $Q^4$), split into irreducible sextics and proper prime powers
(`irr_orbits.txt`), with the class containing the cube of the irreducible quadratic $x^2 + x + (c_2 + 1)$ written
"cube class" (it is the class $\mathrm{Tr}(c_2) = r + 1 \bmod 2$: $x^2 + x + b$ is irreducible iff $\mathrm{Tr}(b) = 1$):

| window class | irreducible sextics | proper powers | $PP$ |
|---|---|---|---|
| $c_1 = 0$ | $(Q^4 - Q^2)/6$ | $(Q^2 - 1)/3$ squares of trace-0 cubics $+ 1$ sixth power | $(Q^4 - Q^2)/6 + (Q^2-1)/3 + 1$ |
| cube class | $(Q^4 - Q^2)/6 + (Q^2 - 1)/3$ | 1 cube | the same |
| other class | $(Q^4 - Q^2)/6$ | 0 | $(Q^4 - Q^2)/6$ |

Checked at $r = 3$ (672, 693, 672; 21 squares), $r = 4$ (10880, 10965, 10880; 85 squares) and $r = 5$
(PP 174934, 174934, 174592 from `orbits_r5.txt`: $(Q^4 - Q^2)/6 = 174592$, $(Q^2 - 1)/3 = 341$; the $r = 5$ data
were computed before the formulas were written down and were not used to fit them).

Derived: the $c_1 = 0$ row. Elements $\alpha \in \mathbf F_{Q^6}$ with $\mathrm{Tr}_{Q^6/Q}(\alpha) = 0$ number
$Q^5$; of these, all $Q^3$ elements of $\mathbf F_{Q^3}$ (the trace is $\mathrm{Tr}_{Q^3/Q}(2\alpha) = 0$), the $Q$
trace-0 elements of $\mathbf F_{Q^2}$ ($\mathrm{Tr}_{Q^6/Q} = \mathrm{Tr}_{Q^2/Q}(3\alpha)$) and all $Q$ elements of
$\mathbf F_Q$ (trace $6\alpha = 0$) have smaller degree; inclusion-exclusion gives $Q^5 - Q^3 - Q + Q = Q^5 - Q^3$
elements of exact degree 6, i.e. $(Q^5 - Q^3)/6$ irreducible sextics with $c_1 = 0$, spread equally over the $Q$
values of $c_2$ by section 2: $(Q^4 - Q^2)/6$ each. Squares of cubics $(x^3 + b_1 x^2 + \dots)^2 = x^6 + b_1^2 x^4 + \dots$
have $c_1 = 0$, $c_2 = b_1^2$, so the window $c_2 = 0$ holds the squares of the trace-0 irreducible cubics,
$(Q^3 - Q)/(3Q) = (Q^2 - 1)/3$ of them, plus $x^6$. Likewise the total with $c_1 = 1$ is $(Q^5 - Q)/6$
(only the $Q$ elements of $\mathbf F_{Q^2}$ with $\mathrm{Tr}_{Q^2/Q} = 1$ are removed), which matches the sum of
the two classes: $r=3$: $4(693 + 672) = 5460 = (32768 - 8)/6$.

Computed, not derived: the split $(Q^2 - 1)/3$ between the two $c_1 \ne 0$ classes. It is a trace-and-subtrace
count (the refinement of Carlitz's trace count to the second coefficient, Kuz'min 1991, Cattell et al. 2003 for
$\mathbf F_2$; literature recalled, not verified here). The identity $PP(c_1 = 0) = PP(\text{cube class})$ is new to
us and exact at $r = 3, 4, 5$.

## 5. The h35 observation (ii) explained (refuted as an observation: artefact)

PARI's `ffgen(2^r)` is not a primitive element in general: its multiplicative order is 3, 5, 63, 85, 11, 13, 16383,
21845, 19, 1048575, 4194303 for $r = 2, 4, \dots, 22$ (`ffgen_check.txt`). h35 set $\zeta = g^{(Q-1)/3}$ with
$g = $ `ffgen`, which equals 1 whenever $3 \nmid \mathrm{ord}(g)$: at $r = 4, 8, 10, 12, 16, 18$. The "8 choices of
$\zeta$" at $r = 12$ and $18$ were all $\zeta = 1$, hence identical; at $r = 6$ `ffgen` is primitive and the
choices differ. Not a symmetry.

Corrected $d = 2$ sequences with a genuine $\zeta$ of order 3 (`ffprimroot`), $j = 1..9$ (`seq_d2_corrected.json`):
spec C: $N$ = 30, 148, 414, 1816, 7110, 28180, 115950, 460456, 1828566; $PP$ = 1, 2, 15, 48, 161, 726, 2773, 10832, 43803.
spec D: $N$ = 24, 116, 462, 1820, 7134, 28544, 114558, 459020, 1836030; $PP$ = 0, 4, 15, 48, 155, 690, 2653, 11136, 43029.
h35's stored values at $j = 2, 4, 5, 6, 8, 9$ are those of the $\mathbf F_2$ windows $x^6 + x^5 + x + c$ and
$x^6 + x^3 + x + c$ instead. Berlekamp-Massey on the corrected 9 terms: profile 1,1,2,2,3,3,4,4,5 (no recurrence of
order $\le 4$ detected), consistent with h35's "$B \ge 5$" but now on the right data; the exact $B$ stays open.
Spec A and the registered 3/3 of h35 are unaffected (section 3: spec A is $\mathbf F_2$-equivalent for every
$\zeta$ of order 3, and at $j = 7, 8, 9$ `ffgen` happens to be primitive at $r = 14$? no: order 16383 at $r = 14$,
21845 at $r = 16$, 19 at $r = 18$; $3 \mid 16383$, $3 \nmid 21845$, $3 \nmid 19$: at $r = 16, 18$ spec A was also
run with $\zeta = 1$, i.e. literally over $\mathbf F_2$, so the match with the $\mathbf F_2$ recurrence there is
trivial, and only $j = 7$ was a genuine test).

## 6. Dictionary line

| | $\mathbf F_q[t]$ | $\mathbf Z$ |
|---|---|---|
| symmetry of a window | $\mathrm{AGL}(1, \mathbf F_Q)$, order $Q(Q-1)$, maps windows to windows | none: $\mathbf Z$ has no automorphism but the identity, and $n \mapsto n + h$ does not preserve $(p, p+h]$ as a set of the same kind |
| effect | $Q^5$ windows fall into $\approx Q^3$ orbits; $PP$ depends only on the orbit; three orbits when two coefficients are fixed | every window is its own case |
| field of definition | an orbit meeting $\mathbf F_2^5$ is computed over $\mathbf F_2$ (zeta route, polylog) | no base change (section 67) |
| exact counts | $PP$ of a two-coefficient window is one of two closed forms | $\pi(p + h) - \pi(p)$ has no closed form |

The affine symmetry is the mechanism behind h35's field-of-definition law and it is specific to the function
field; it is not an obstacle that could be transported to $\mathbf Z$, it is an asset that $\mathbf Z$ lacks.
