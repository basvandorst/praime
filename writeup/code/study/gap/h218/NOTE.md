# h218 — idea 24: the degree-$d$ piecewise-floor model lower bound (point 49)

Registered 22:11 UTC, 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 22:15–22:40 UTC.
Scripts: `dd_identity.py`, `piece_len.py`, `count.py`, `verify.py`; data `dd_identity.json`,
`piece_len.json`, `count.json`, `verify.json`, logs `piece_len.log`, `count.log`.

## 1. The model

**$\mathcal M_d$ (degree-$d$ piecewise-floor model), on the range $(z, A]$, $A = \lfloor\sqrt Y\rfloor$.**
A representation is a partition of the integers of $(z, A]$ into consecutive pieces
$I_1, \dots, I_E$, each carrying one real polynomial $P_i$ of degree $\le d$ with

$$\lfloor P_i(t)\rfloor = \lfloor Y/t\rfloor \qquad\text{for every integer } t \in I_i .$$

Cost $= E + z$: one unit per piece, plus $z$ for direct evaluation below $z$. The per-piece
primitive $\sum_{t\in I}\lfloor P(t)\rfloor$ is assumed **free** (cost $\mathrm{poly}(d, \log Y)$).

Three remarks on the definition, all needed later.

1. *Pointwise agreement is the right condition, and the hull satisfies it.* On a hull edge the line
   $\ell$ lies above the hyperbola with no lattice point in between, so no integer lies in
   $(Y/t, \ell(t)]$ and therefore $\lfloor \ell(t)\rfloor = \lfloor Y/t\rfloor$ at every column of the
   edge. So the $d = 1$ case of $\mathcal M_d$ contains the hull method, which is the point of the model.
2. *The free primitive is the model's idealisation, and it is exactly idea 19's open problem.* For
   $d = 1$ the primitive is Euclid's floor sum (genuinely polylog); for $d \ge 2$ no polylog algorithm
   for $\sum_{t\le N}\lfloor P(t)\rfloor$ is known, and idea 21 argues the $d = 2$ rung may cost a class
   number per piece. **The theorem below therefore bounds a piece count, never a running time.**
3. *Relation to section 138.* $\mathcal M_1$ is a **sub-model** of section 138's signed-polygon model
   (a partition into intervals with one line each is one of its representations), so the $d = 1$ case of
   Theorem 1 is *weaker* than section 138's $Y^{1/3}/9$; see §6. The gain here is the degree.

Throughout $\ell_d(x) := \bigl(x^{d+2}/Y\bigr)^{1/(d+1)}$ (idea 17's piece length), so
$\ell_d(x) \le 1 \iff x \le Y^{1/(d+2)}$.

## 2. Lemma 1$_d$: the divided difference (proved, verified exactly)

**Lemma 1$_d$.** For $f(t) = Y/t$ and any distinct nodes $t_0, \dots, t_{d+1}$,

$$f[t_0, \dots, t_{d+1}] \;=\; \frac{(-1)^{d+1}Y}{t_0t_1\cdots t_{d+1}},$$

and for consecutive integers $t_i = x + i$ the forward difference is
$\Delta^{d+1}f(x) = (d+1)!\,(-1)^{d+1}Y/\bigl(x(x+1)\cdots(x+d+1)\bigr)$.

*Proof.* Induction on the order, from $f[t_i, t_j] = \frac{Y/t_i - Y/t_j}{t_i - t_j} = -Y/(t_it_j)$;
equally, $1/t = \int_0^\infty e^{-ts}ds$ and divided differences of $e^{-ts}$ give
$(-1)^{d+1}s^{d+1}/(d+1)!$ on integration. The forward-difference form is the standard identity
$f[x, \dots, x+n] = \Delta^nf(x)/n!$ for unit spacing. $\square$

**Verified** (`dd_identity.py`): exact in sympy for $d = 1,\dots,6$, both for general symbolic nodes and
for consecutive integers, and the forward-difference form likewise (all `True`); exact in `Fraction`
arithmetic at $(Y, x) = (10^8, 97), (10^8, 4637), (10^{10}, 2154), (10^{10}, 99991), (10^{12}, 10^4+7)$
for $d = 1, \dots, 4$ — every case equality, no error term. The normalised magnitude
$|f[\cdot]|x^{d+2}/Y$ is $0.9698, 0.9994, 0.9986, 1.0000, 0.9997$ ($d=1$) and
$0.9035, 0.9978, 0.9954, 0.9999, 0.9990$ ($d=3$): the divided difference is $\asymp Y/x^{d+2}$ with
constant $1$, as the lower bound needs. **P1 holds in full.**

## 3. Lemma 2$_d$: the piece-length bound (proved)

Write a piece as the integers of $[u, u+\ell]$, so it holds $\ell + 1$ points and has **span** $\ell$.
(The count/span distinction is where my own first validation script went wrong; see §7.)

**Lemma 2$_d$.** Let $P$ be real of degree $\le d$ with $\lfloor P(t)\rfloor = \lfloor Y/t\rfloor$ for
every integer $t \in [u, u+\ell]$, $u \ge 1$, and suppose $\ell \ge d+1$. Put $s = \lfloor \ell/(d+1)\rfloor \ge 1$
and $t_i = u + is$ $(i = 0, \dots, d+1)$, all inside the piece since $(d+1)s \le \ell$. Then

$$\frac{Y}{(u+\ell)^{d+2}} \;\le\; \frac{Y}{t_0\cdots t_{d+1}} \;<\; \frac{2^{d+1}}{(d+1)!\;s^{d+1}},
\tag{3.1}$$

and consequently, for $\ell \ge 2(d+1)$,

$$\ell^{\,d+1} \;<\; \frac{\bigl(4(d+1)\bigr)^{d+1}}{(d+1)!}\cdot\frac{(u+\ell)^{d+2}}{Y},
\qquad\text{i.e.}\qquad \ell \;<\; C_d\,\ell_d(u+\ell), \qquad
C_d := \left(\frac{(4(d+1))^{d+1}}{(d+1)!}\right)^{\!1/(d+1)} .
\tag{3.2}$$

*Proof.* Put $g = f - P$ with $f(t) = Y/t$. At every integer of the piece both $P(t)$ and $Y/t$ lie in
$[\lfloor Y/t\rfloor, \lfloor Y/t\rfloor + 1)$, so $|g(t)| < 1$. Since $\deg P \le d$ and we use $d+2$
nodes, $g[t_0,\dots,t_{d+1}] = f[t_0,\dots,t_{d+1}]$, which Lemma 1$_d$ evaluates. On the other side,
$$g[t_0,\dots,t_{d+1}] = \sum_{i=0}^{d+1}\frac{g(t_i)}{\prod_{j\ne i}(t_i-t_j)},\qquad
\prod_{j\ne i}(t_i-t_j) = s^{d+1}(-1)^{d+1-i}\,i!\,(d+1-i)!,$$
so $|g[\cdot]| < s^{-(d+1)}\sum_i \binom{d+1}{i}/(d+1)! = 2^{d+1}/\bigl((d+1)!\,s^{d+1}\bigr)$. With
$t_i \le u+\ell$ this is (3.1). For (3.2) use $s > \ell/(d+1) - 1 \ge \ell/(2(d+1))$, valid once
$\ell \ge 2(d+1)$. $\square$

$C_d$ is **increasing in $d$ and bounded**: $C_1 = \sqrt{32} = 5.656854$, $C_2 = 288^{1/3} = 6.603854$,
$C_3 = 7.228816$, $C_4 = 7.677039$, $C_{10} \to$, $C_d \nearrow 4e = 10.873127$ (since
$(d+1)/((d+1)!)^{1/(d+1)} \to e$). That boundedness is what makes the $d$-dependence of the final
constant polynomial rather than exponential.

**Lemma 3$_d$ (threshold; the case $s = 1$).** If a degree-$\le d$ polynomial matches the floor at
$d+2$ *consecutive* integers starting at $u$, then $Y\,(d+1)! < 2^{d+1}(u+d+1)^{d+2}$, i.e.

$$u + d + 1 \;>\; x^{\ast}_d := \left(\frac{(d+1)!}{2^{d+1}}\right)^{1/(d+2)} Y^{1/(d+2)},$$

with coefficient $0.793701, 0.930605, 1.084472, 1.246441$ for $d = 1, 2, 3, 4$. **Below $x^{\ast}_d$
every piece holds at most $d+1$ integers.**

## 4. Theorem 1: the count (proved)

**Theorem 1.** Let $Y > Y_d := \bigl(C_d^{\,d+1}2^{d+2}\bigr)^2$ ($Y_1 = 65\,536$, $Y_2 = 2.12\cdot10^7$,
$Y_3 = 7.64\cdot10^9$). For every representation in $\mathcal M_d$ on $(z, A]$,

$$E \;\ge\; \frac{1}{W_d}\sum_{z < x \le A}\min\!\left(1, \frac{1}{\ell_d(x)}\right),
\qquad W_d := \max\bigl(2d+3,\; 4C_d + 1\bigr),$$

and hence, since the sum is at least $Y^{1/(d+2)} - z$,

$$\boxed{\;E + z \;\ge\; \frac{Y^{1/(d+2)}}{W_d + 1}\;}$$

$W_1 = 23.627$, $W_2 = 27.415$, $W_3 = 29.915$; $W_d = 2d+3$ once $2d+3 > 4C_d+1$ (from $d = 21$), so $W_d \asymp 2d$.

*Proof.* Give $x$ the weight $w(x) = \min(1, 1/\ell_d(x))$; $\ell_d$ is increasing, so for a piece
spanning $[u, u+\ell]$ every $x$ in it has $w(x) \le \min(1, 1/\ell_d(u))$ and the piece carries weight
at most $(\ell+1)\min(1, 1/\ell_d(u))$.

*No piece more than doubles.* If $\ell > u$ then $u + \ell < 2\ell$, and (3.2) gives
$\ell < C_d(2\ell)^{(d+2)/(d+1)}Y^{-1/(d+1)}$, i.e. $\ell > Y/\bigl(C_d^{d+1}2^{d+2}\bigr)$; with
$\ell \le A = \sqrt Y$ this forces $Y \le Y_d$. So for $Y > Y_d$ every piece has $\ell \le u$ — there are
no exceptional pieces at all, which is cleaner than the dyadic bookkeeping I expected.

*Weight per piece.* With $\ell \le u$ we have $u + \ell \le 2u$, so
$\ell_d(u+\ell) \le 2^{(d+2)/(d+1)}\ell_d(u) \le 4\ell_d(u)$, and (3.2) with the trivial branch gives
$\ell + 1 \le \max\bigl(2(d+1), 4C_d\,\ell_d(u)\bigr) + 1$. If $\ell_d(u) \le 1$ the weight is at most
$\ell+1 \le \max(d+2, 4C_d+1)$ (using $\ell+1 \le d+2$ in the trivial branch, by Lemma 3$_d$'s
mechanism); if $\ell_d(u) > 1$ the weight is at most $(\ell+1)/\ell_d(u) \le \max(d+2, 4C_d+1)$. Either
way $\le W_d$. Summing over pieces gives the first display; $\ell_d(x)\le 1$ for $x \le Y^{1/(d+2)}$
gives the second. Finally $\max\bigl(z, (Y^{1/(d+2)}-z)/W_d\bigr)$ is minimised at
$z = Y^{1/(d+2)}/(W_d+1)$, which is the boxed form. $\square$

**Matching idea 17.** The upper bound is $E \asymp \int_z^A dx/\ell_d(x) \asymp (d+1)Y^{1/(d+1)}z^{-1/(d+1)}$,
balanced against $z$ at $z = Y^{1/(d+2)}$ for cost $Y^{1/(d+2)}$. **Upper and lower bound agree in the
exponent $1/(d+2)$ for every $d$**, and the constants differ by $W_d + 1 \asymp d$.

**Corollary (what 49 and 50 were asking).** If a method in $\mathcal M_d$ runs in $\log^c Y$ then
$Y^{1/(d+2)} \le (W_d+1)\log^cY$, so

$$d + 2 \;\ge\; \frac{\ln Y}{\ln(W_d+1) + c\ln\ln Y} \;\gg\; \frac{\ln Y}{(1+c)\ln\ln Y}.$$

**Polylog in this model requires degree $\gg \log Y/\log\log Y$ — unbounded degree, hence a method that
uses the arithmetic of $Y$ and not only approximation.** (At $Y = 10^{12}$, $c = 1$: degree $\ge 4.2$.)

## 5. Numerics

The predicate "does a degree-$\le d$ polynomial match $\lfloor Y/t\rfloor$ on $L$ consecutive integers"
is decided exactly by an LP in the $d+1$ Chebyshev coefficients plus a margin $\varepsilon$
(`piece_len.py`): feasible iff $\max\varepsilon > 0$. It is monotone in $L$ (restriction), so the
longest stretch is found by doubling and bisection. $Y = 100\,283\,325$ and $10\,037\,937\,516$ (random).

**Lemma 2$_d$ in the data (P2).** Over 14 geometrically spaced $x$ per $(Y, d)$, the measured longest
stretch never violates the lemma: **$0$ violations of the $\max$ form in all six $(Y,d)$ tables**. On the
non-trivial branch (where $C_d\ell_d \ge 2(d+1)$ binds) the ratio $L/\ell_d(u+\ell)$ is

| $Y$ | $d$ | $C_d$ | min | median | max |
|---|---|---|---|---|---|
| $1.00\cdot10^8$ | 1 | 5.657 | 1.206 | 1.860 | 3.137 |
| $1.00\cdot10^8$ | 2 | 6.604 | 1.032 | 1.796 | 2.911 |
| $1.00\cdot10^8$ | 3 | 7.229 | 1.160 | 1.976 | 3.088 |
| $1.00\cdot10^{10}$ | 1 | 5.657 | 0.687 | 1.406 | 2.249 |
| $1.00\cdot10^{10}$ | 2 | 6.604 | 0.929 | 1.658 | 3.608 |
| $1.00\cdot10^{10}$ | 3 | 7.229 | 0.913 | 1.748 | 3.015 |

So the lemma is correct and tight within a factor $2$–$3$: the exponent of $\ell_d$ is right and $C_d$ is
not sharp. The *bare* clause I registered ("ratio $\le C_d$ at every $x$") **fails** at 6 of 84 points,
all with $L \le 2(d+1)$, where interpolation through $\le d+1$ points is free and the lemma's trivial
branch applies; the registered clause was naive, the lemma is not.

**Lemma 3$_d$ in the data (P3).** Zero stretches of $d+2$ consecutive integers below $x^{\ast}_d$ in all
six tables (60 values of $x$ tested per table). The first success above $x^{\ast}_d$ occurs at
$530/368.8 = 1.44$, $115/93.1 = 1.24$, $50/43.2 = 1.16$ ($Y = 10^8$) and $1.44$, $1.17$, $1.30$
($Y = 10^{10}$) times $x^{\ast}_d$ — inside the registered factor 4, and close enough that the threshold
constant is nearly sharp. **P3 holds in full.**

**The exponent (P4).** Exact greedy maximal partition of $[z, 2z]$, $z = Y^{1/(d+2)}$, over
$Y = 10^6, 10^7, 10^8, 10^9, 10^{10}$ (`count.py`, `count.log`):

| $d$ | pieces on $[z,2z]$ | mean piece length | fitted exponent | $1/(d+2)$ |
|---|---|---|---|---|
| 1 | 29, 66, 139, 305, 661 | 3.45, 3.26, 3.34, 3.28, 3.26 | **0.3380** | 0.3333 |
| 2 | 7, 13, 23, 41, 69 | 4.57, 4.31, 4.35, 4.34, 4.58 | **0.2486** | 0.2500 |
| 3 | 4, 5, 8, 13, 20 | 4.00, 5.00, 5.00, 4.85, 5.00 | **0.1813** | 0.2000 |

Near the threshold the pieces are of bounded length ($\le 7$ everywhere, mean $3.3$–$5.0$, growing like
$d$) — that is the content of the lower bound, and the count is proportional to the range.

*Range of validity.* Theorem 1's no-doubling step needs $Y > Y_d$; at $d = 3$ that is $Y > 7.64\cdot10^9$, so of the $d = 3$ rows only $10^{10}$ is covered by the theorem. Lemmas 2$_d$ and 3$_d$ hold at every $Y$ and were verified at every sampled $Y$, and no piece in any run came near doubling its left endpoint. $d = 3$ is
$0.019$ low because the counts there are $4$–$20$ (discretisation), inside the registered $0.03$ but
visibly biased; $d = 1, 2$ are within $0.005$. The weight sum's own exponent is $0.3575, 0.2738, 0.2254$
— slightly above $1/(d+2)$, as it must be, since the sum includes the tail where $\ell_d > 1$.

Absolute bounds at $Y = 10^{10}$: weight sums $3676.4, 809.2, 328.4$, so $E \ge 155.6, 29.5, 11.0$ and
$E + z \ge 87.5, 11.1, 3.2$ against the measured greedy counts and against idea 17's upper bound
$4308.9, 948.7, 400.0$. The bound is a factor $\approx 25$ below the truth, as the constant $W_d$ says.

## 6. Independent validation (`verify.py`, `verify.json`)

1. **Feasible direction, exact.** For 13 stretches the LP called feasible, the returned polynomial was
   rounded to rationals with denominator $10^{15}$ and $\lfloor P(t)\rfloor = Y\,\mathrm{div}\,t$ checked
   in `Fraction` arithmetic at every integer of the stretch: **13 of 13 confirmed**, no floats involved.
2. **The lemma's own inequality, exact integers.** For all 66 measured maxima with $L \ge d+2$, both
   (3.1) (the proof step, as an integer inequality $Y(d+1)!s^{d+1} < 2^{d+1}\prod t_i$) and the displayed
   form (3.2) hold: **0 failures of either**, minimum slack $1.765$, median slack $8.572$.
3. **Constants** recomputed with exact factorials: $C_d$ and $x^{\ast}_d$ as above, limit $4e = 10.873127$.
4. **Brute force, $d = 1$.** Feasibility re-decided by exact rational vertex enumeration of the
   $(a,b)$ polygon: at 4 base points the exact method agrees with the LP both at $L$ and at $L+1$
   (feasible / infeasible), **4 of 4**.

**Against section 138 (P5).** At $Y = 10^8$, $d = 1$: this theorem gives $E \ge 30.8$, section 138 gives
$Y^{1/3}/9 = 51.6$. Section 138 is stronger and its model is larger, exactly as registered — $\mathcal M_1$
is a sub-model. The new content is the degree: 138 is the case $d = 1$ of a family whose exponent is
$1/(d+2)$, and the family is what refutes the ladder's hope.

## 7. Errors found in my own work, recorded

- **Count versus span.** The first `verify.py` used $s = L/(d+1)$ with $L$ the number of integers,
  reporting 16 proof-step failures of 84. The piece of $L$ integers has span $L-1$, so
  $s = \lfloor (L-1)/(d+1)\rfloor$ and the lemma needs $L \ge d+2$ points, not $d+1$. After the fix: 0
  failures of 66. The write-up states the lemma in the span, which is the only safe convention.
- **Registered P2's bare clause** ignored the trivial branch and fails at 6 points; the lemma's $\max$
  form holds everywhere. Scored as a failure of my prediction, not of the lemma.
- `count.py` printed $W_d = \max(2(d+1), 4C_d) = 22.63, 26.42, 28.92$; the proof gives
  $W_d = \max(2d+3, 4C_d+1) = 23.63, 27.415, 29.915$. The $\le 4$ % difference is immaterial but the
  numbers quoted in this note are the corrected ones (`count.json` holds the uncorrected `LB` field).

## 8. What the theorem does and does not say

- It is a lower bound **in a model**, not for all algorithms. Section 141 is explicit that no
  lower-bound technique survives floor in general, and $\mathcal M_d$ charges nothing for *finding* the
  pieces — the same idealisation as section 138.
- It does **not** bound the window parity. Theorem W (section 141) shows the window shell costs
  $\Theta(h\ln Y)$ pieces, polylog: the wall for 49 is "cheap to evaluate, expensive to locate", and this
  theorem speaks only to evaluation of the full count.
- It does **not** meet point 49's stated alternative, which asks for a lower bound in a *uniform integer
  model with floor*. $\mathcal M_d$ is an approximation model with a free primitive, so **no point**.
- The $d \to \infty$ limit is consistent with the known algorithms: the hull/Farey $x^{1/3}$ methods are
  the case $d = 1$ (§1.1) and meet the bound; Li's $N^{9/28}$ (section 138's note, recall) uses factoring
  and Voronoi summation, which is not a piecewise polynomial floor representation and is therefore
  outside $\mathcal M_d$ — as it must be, since $9/28 < 1/3$ with bounded degree would contradict
  Theorem 1. **That consistency is the theorem's best evidence that the model is the right one.**
- The honest reading: *approximation alone cannot reach polylog; the ladder of idea 17 needs unbounded
  degree, and idea 21 says each rung beyond $d=1$ must first pay for the primitive.*
