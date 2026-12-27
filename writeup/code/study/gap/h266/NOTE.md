# h266 — idea 43: Estermann's functional equation on short intervals

**Verdict: disproved.** The exchange is an **involution with an invariant denominator**, so
the proposed iteration does not exist; on the band it is **exactly neutral at $q = 1$ and
expands by $q^2$ for every twist**, because the band width is precisely the fixed point of
the duality; and the branching factor per step is $\asymp 0.39\,Y^{1/3}$, a power of $Y$.
The idea's own stated killer is wrong on two counts, and its circularity is **weak**.

## 0. What was tested

The clause: *"Iterating such exchanges with changing $a/q$ is the analogue of Euclid for
divisor sums … Write the iteration and see whether it terminates in polylog steps for the
band-divisor count."*

Registered in `PREDICTION.txt` (sha256 `d189a422…a7f0`) before any computation. Order of
work, stated honestly: the functional equation's **statement** was obtained first — one
cannot register predictions about an equation one has not written down — and no clause had
been computed when the file was hashed.

## 1. Provenance, including a correction to the brief

My brief said `references/LiYang_2308.14859.pdf` "uses Voronoi; read it". **It does not.**
That paper (Li–Yang, *An improvement on Gauss's Circle Problem and Dirichlet's Divisor
Problem*) runs on **Bombieri–Iwaniec**: `Voronoi` 0 hits, `Estermann` 0, `Kloosterman` 0,
against `Bombieri` 11 and `spacing` 25. So the repo holds **no** source for the Estermann
functional equation, and this note does not rest on one.

The statement was taken from the literature (web sweep): the Estermann functional equation
for $D(s, a/q)$ exchanges $a$ with its **inverse $\bar a$ modulo $q$** — the denominator
$q$ is *invariant* — and it is "essentially equivalent to Voronoi summation" (the twisted
$\mathrm{GL}_2$ Voronoi formula). The summation form used here, with $a\bar a \equiv 1
\pmod q$:

$$\sum_n d(n)\,e(an/q) f(n) \;=\; \frac1q\int_0^\infty\bigl(\log(x/q^2)+2\gamma\bigr)f(x)\,dx$$
$$\;+\;\frac1q\sum_n d(n)\,e(-\bar a n/q)\int_0^\infty f(x)\bigl(-2\pi Y_0(4\pi\sqrt{nx}/q)\bigr)dx
\;+\;\frac4q\sum_n d(n)\,e(+\bar a n/q)\int_0^\infty f(x)K_0(4\pi\sqrt{nx}/q)\,dx.$$

**The idea's phrase "with Kloosterman phases" is loose**: a single additive twist dualises
to a *single inverse residue*, not a Kloosterman sum. Kloosterman sums appear only when one
*averages over $a/q$*. This matters, because the inverse residue is exactly what makes the
map an involution (item 3).

**P1 — the identity verified numerically.** `voronoi.py`, mpmath at 20 digits, $f$ a
Gaussian centred at $N = 8\sigma$ with $\sigma = 1.7q^2$ (so the dual series decays at a
uniform rate), lower integration limit $N - 7\sigma > 0$ because $Y_0$ is log-singular at
$0$ (neglected tail $\sim 2\cdot10^{-11}$):

| $a/q$ | $\bar a$ | $N$ | LHS | relative error |
|---|---|---|---|---|
| $1/1$ | — | 13.6 | $15.9598574766$ | $1.378\cdot10^{-13}$ |
| $2/5$ | 3 | 340.0 | $80.233106576 - 0.144888326474i$ | $1.390\cdot10^{-12}$ |
| $3/7$ | 5 | 666.4 | $112.122835191 - 0.330774075107i$ | $1.149\cdot10^{-12}$ |
| $5/12$ | 5 | 1958.4 | $192.594021924 + 0.296297695529i$ | $1.141\cdot10^{-12}$ |

**P1 PASS** at all four (`voronoi.json`). The $q = 1$ case does not test the $\bar a$ phase —
the twist is trivial there — but the three twisted cases reproduce a non-trivial imaginary
part to ten digits, so the **inverse-residue phase itself is verified**, not just the
magnitude. Each case used 60 dual terms (the cap) at 62–75 s.

## 2. The lengths, corrected

For a twisted sum of $H$ terms near $N$ the dual length is set by where the Voronoi
kernel's phase $4\pi\sqrt{nx}/q$ stops varying across the support,
$\frac{d}{dx}\bigl(4\pi\sqrt{nx}/q\bigr)\cdot H = 2\pi H\sqrt{n/N}/q < 1$:

$$K_{\rm eff} \;=\; \frac{q^2N}{(2\pi H)^2}.$$

Two corrections to the idea follow (`ledger.py`, exact symbolic algebra, `ledger.json`):

1. **The idea's $q^2/N$ is the $H \asymp N$ case only** — the full dyadic range. The band is
   $H \ll N$, where the dual length is $q^2N/H^2$, a different quantity.
2. **The idea's criterion "$q < \sqrt N$" is wrong even in its own reading.** With dual
   length $q^2/N$ against primal length $N$, contraction means $q^2/N < N \iff q < N$,
   not $q < \sqrt N$. The exponent is off by a factor two.

## 3. The iteration does not exist: $q$ is invariant and the map is an involution

Under the functional equation the denominator does not change; only $a \mapsto -\bar a$.
Two steps return the start, since $-(-\bar a)^{-1} \equiv a \pmod q$.

**P2 held: 0 failures in 12232 pairs** $(a,q)$ over every $q \le 200$ and every $a$ coprime
to $q$ (`invol.py`, `invol.json`), and every orbit of $a \mapsto -\bar a$ has length **1 or
2** — never longer (checked for $3 \le q \le 60$; length 1 is the fixed point
$a^2 \equiv -1$).

So "iterating with changing $a/q$" does not describe anything: for an **exact** rational
twist there is no new rational to move to, and the length returns, $N \to q^2/N \to N$.
This is **section 287's finding in a second frame** — idea 19's quadratic reciprocity was
also an involution, one swap and not a recursion. Euclid reduces the denominator; Voronoi
preserves it and inverts the numerator. The analogy in the idea is false at the group level.

(A changing $a/q$ does occur in van der Corput's B-process, but there the *phase function*
is re-approximated at each step. An exact additive twist has no phase function to
re-approximate. That is the distinction the idea elides.)

## 4. The contraction ledger: the band is the fixed point (P4, held exactly)

$H \mapsto N/H^2$ has the unique fixed point $H = N^{1/3}$ — sympy, exact. **The band width
is that fixed point.** With $H = cY^{1/3}$ and $N = Y$,

$$\frac{\text{dual}}{\text{primal}} \;=\; \frac{q^2 Y/(cY^{1/3})^2}{cY^{1/3}} \;=\; \frac{q^2}{c^3},$$

**independent of $Y$ entirely**. At $c = 1.31$ (the project's band) the ratio is
$0.4448\,q^2$, and contraction requires

$$q^2 < c^3 = 2.248091, \qquad\text{i.e.}\qquad q \le 1.4994.$$

**Only $q = 1$ does not expand, and $q = 1$ is neutral** — a constant, no power of $Y$ in
either direction. Every twist with $q \ge 2$ expands by $q^2/c^3$. This is section 303's
Theorem D seen from the Voronoi side: the project's operating point is a duality fixed
point by construction, so an exchange method cannot move it.

What the Farey structure forces is the opposite of helpful: the cells carry denominators up
to $K_0 = 1.1447\,Y^{1/6}$, with measured **mean $k$ of $15.59$, $21.92$, $31.77$** at
$Y = 10^8, 10^9, 10^{10}$ ($0.62$–$0.61$ of $K_0$), so the typical step expands by
$k^2/c^3 = 108$, $214$, $449$ — itself growing like $Y^{1/3}$.

## 5. The branching factor (P5, failed as registered — in the harsher direction)

Even a contracting step must not multiply. Per step the sum must be dissected into Farey
cells, one rational per cell. Measured (`branch.py`, `branch.json`) as the number of
distinct best rational approximations $j/k$, $k \le K_0$, to $\{Y/x^2\}$ over a block
$x \in (X, 2X]$, $X = \lfloor\sqrt Y\rfloor/2$, in exact integers:

| $Y$ | $K_0$ | block | distinct cells | $/K_0$ | $/Y^{1/3}$ |
|---|---|---|---|---|---|
| $10^8$ | 25 | 5000 | 201 | 8.04 | 0.433 |
| $10^9$ | 36 | 15811 | 397 | 11.03 | 0.397 |
| $10^{10}$ | 52 | 50000 | 831 | 15.98 | 0.386 |
| $14460546197$ (random) | 56 | 60126 | 965 | 17.23 | 0.396 |

**I registered $\asymp K_0 = Y^{1/6}$ and the truth is $\asymp 0.39\,Y^{1/3}$ — the square
of what I predicted.** P5 therefore **failed**, in the direction that strengthens the
verdict; the ratio to $K_0$ is itself growing like $K_0$. The random-$Y$ control sits on the
same law (0.396 against 0.386), so this is not a $Y = 10^k$ artefact. Consistent with
section 215's independently measured $0.30\,Y^{1/3}$ passages per block (a different
normalisation of the same count).

A branching factor that is a power of $Y$ kills polylog termination **independently of the
contraction**: after $s$ steps the tree has width $(0.39Y^{1/3})^s$.

## 6. P3 failed, and its statistic is retired as noise

I registered the least dual truncation $K^{\ast}$ reproducing the exact band count
$\sum_{Y<n\le Y+H}d(n)$ (hyperbola method) to within 1, predicting exponent $1/3$. Measured
(`dual.py`, `dual_main.json`; held out `heldout.py`, `dual_heldout.json`):

| $Y$ | $H$ | exact count | $K^{\ast}$ | $K^{\ast}/H$ |
|---|---|---|---|---|
| $10^8$ | 608 | 11554 | 881 | 1.45 |
| $10^9$ | 1310 | 28098 | 1770 | 1.35 |
| $10^{10}$ | 2822 | 68052 | 16188 | 5.74 |
| $10^{12}$ (held out) | 13100 | 374592 | **not reached by $K = 4\cdot10^5$** | $> 30$ |
| $11157694669$ (held out, random) | 2927 | 71439 | 960 | **0.33** |

The fitted exponent over the first three is $0.632$ (and $0.961$ on the last leg), outside
the registered $[0.28, 0.39]$: **P3 failed.** The held-out pair settles *why*, and it is my
error, not the band's: $K^{\ast}/H$ ranges from $0.33$ to above $30$ across five $Y$, so the
statistic is a first crossing of a fluctuating residual and carries no exponent at all. I
also conflated two different lengths in registering it — the *cancellation threshold*
$q^2N/(2\pi H)^2$ (which at $q=1$, $c=1.31$ is $Y^{1/3}/67.75$) with the truncation needed
for *numerical* exactness, which is a harsher and noisier quantity.

**I therefore do not use this measurement in either direction.** The verdict rests on items
3, 4 and 5. Reported here in full because one of its five points ($0.33H$, the random $Y$)
runs *against* the verdict's direction and would otherwise be invisible.

## 7. The idea's killer: circularity is weak, not strong (P6)

The killer says a Farey choice of $a/q$ "means knowing where $Y/x$ is near a rational, which
is the information we are trying to compute". **Weak, not strong.** For a single $x$ the
choice is one continued-fraction expansion — in `branch.py` literally
`Fraction(Y % x**2, x**2).limit_denominator(K_0)`, $O(\log Y)$ exact-integer work, using no
divisor information whatever. Nothing is circular about choosing the rational.

What costs is **enumerating** the cells, not choosing them: $0.39\,Y^{1/3}$ per block
(item 5), which lands exactly on the project's own $Y^{1/3}$ wall. So the obstruction is the
same wall again, reached by a fifth route — not a circularity.

## 8. Verdict

**Disproved**, by two independent mechanisms, neither of which is the idea's own killer:

1. **No iteration exists.** $q$ is invariant and $a \mapsto -\bar a$ is an involution:
   period exactly 2, 0 failures in 12232 pairs, all orbits of length 1 or 2.
2. **No contraction.** dual/primal $= q^2/c^3$ on the band, independent of $Y$, because
   $H = N^{1/3}$ is the exact fixed point of the duality; only $q = 1$ fails to expand and
   it is neutral. Typical Farey $k$ expands by $108$–$449$ over the measured range.
3. **Branching is a power of $Y$**, $0.39\,Y^{1/3}$ per step, which alone forbids polylog
   termination.

And three corrections of record to the idea's own statement: the dual length is $q^2N/H^2$,
not $q^2/N$, off the full dyadic range; its contraction criterion is $q < N$, not
$q < \sqrt N$; and the dual twist is a single inverse residue, not a Kloosterman sum.

**Clauses: P2, P4, P6 held; P1 held at $q=1$ (see section for $q>1$); P3 and P5 failed**,
P5 in the harsher direction and P3 as an unusable statistic.

**Owed:** the $K_{\rm eff}$ formula is a stationary-phase threshold, not a theorem with an
error term, so item 4's ledger is a *scaling* ledger; a rigorous version needs the truncated
twisted Voronoi error term, which I did not obtain from a source. The repo still holds no
source for the Estermann functional equation (item 1).
