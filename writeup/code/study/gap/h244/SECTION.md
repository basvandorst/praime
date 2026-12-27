## 287. Idea 19 (quadratic floor sums): the reciprocity **exists**, is exact in both directions, and is an **involution** — so it is one swap, not a recursion; and on the band it never contracts, because $Y/x^2 \ge 1$ there

Idea 19 asks for a polylog algorithm for $\sum_{t<N}\lfloor \alpha t^2+\beta t+\gamma\rfloor$, and
points at the gap between two facts: the linear case has the three-term Euclid recursion, and the
exponential case has Landsberg–Schaar. Section 285 shows a *fully general* polylog primitive would
compute $h(-q)$, so the open question is the structural one: **is there a bounded-term reciprocity
for the floor version, and does it contract?** It exists. It does not contract.

**1. The transpose, both stages, exact.** Counting the lattice points under the parabola by rows
instead of columns gives, for $a,b,c\ge0$, $q\ge1$, with
$Y=\lfloor (a(N-1)^2+b(N-1)+c)/q\rfloor$ and $g(y)=\#\{0\le t<N: at^2+bt+c<qy\}$,

$$\sum_{t=0}^{N-1}\Big\lfloor\frac{at^2+bt+c}{q}\Big\rfloor \;=\; \sum_{y=1}^{Y}\big(N-g(y)\big),$$

and the dual object $\sum_{y\le M}\lfloor\sqrt{A+By}\rfloor$ transposes back by

$$\sum_{y=1}^{M}\big\lfloor\sqrt{A+By}\big\rfloor \;=\; \sum_{x=1}^{X}\Big(M+1-\max\Big(1,\Big\lceil\frac{x^2-A}{B}\Big\rceil\Big)\Big), \qquad X=\lfloor\sqrt{A+BM}\rfloor .$$

Both in exact integers, $\lceil (x^2-A)/B\rceil = -\lfloor (A-x^2)/B\rfloor$.

| stage | instances | failures |
|---|---|---|
| parabola $\to$ sqrt-curve | 2200 | **0** |
| sqrt-curve $\to$ parabola | 600 | **0** |

So a reciprocity for the floor version does exist, with $O(1)$ terms — the first half of idea 19 is
*confirmed*, against its own stated killer.

**2. The composite is the identity.** The second stage returns a quadratic floor sum with leading
coefficient exactly $1$ and modulus exactly $q$ — the parameters it started from. Measured as a
width: $(N-1)-X$ has median $1$ against the predicted rounding term $q/(2(N-1))$ (median 1.52,
ratio **0.95**), and $X/(N-1)>0.9$ on 98.6 % of 500 random instances. At the class-number instance
$a=1$, $b=c=0$, $N=q$ the two sides are pinned exactly: $Y=q-2$ for all 154 primes
$q\equiv3\ (4)$ in $[7,2000]$, and $X=q-2$, i.e. $(N-1)-X=1$, at every one. Held out at
$q=1000003$ after the verdict was fixed: identity holds, $Y=q-2$, $(N-1)-X=1$, $S=333334333439$.

**3. Why there is no Euclid here, in one line.** The dual of a line is a line of slope $q/a>1$,
which *reduces* mod $a$ — that reduction is Euclid, and it is what makes $d=1$ polylog. The dual of
a parabola is a parabola with leading coefficient exactly $1$ and modulus $q$: **already reduced,
so there is nothing to iterate.** The naive residue split is the same obstruction from the other
side: $t=kq+s$ gives, exactly,

$$\Big\lfloor\frac{a t^2+bt+c}{q}\Big\rfloor = ak^2q+2aks+bk+\Big\lfloor\frac{as^2+bs+c}{q}\Big\rfloor,$$

so $\sum_{t<Kq}$ is a closed form plus $K$ copies of the *same* period sum (0 failures of 200).
The full-period sum is the irreducible kernel, and by section 285 that kernel is $h(-q)$.

**4. The contraction criterion is the range, and on the band it is $\ge 1$.** The dual length is the
*range* of $f$ over the piece, not the size of its quadratic part. For a degree-2 band piece at
$x_0$ ($\alpha=Y/x_0^3$, $\beta=Y/x_0^2$, $\ell=(x_0^4/Y)^{1/3}$) the measured ratio is

| $Y$ | $x_0$ | $\ell$ | range$/\ell$ | $\beta=Y/x_0^2$ | contracts? |
|---|---|---|---|---|---|
| 1e10 | $Y^{0.40}$ | 99 | 98.02 | 100.0 | no |
| 1e10 | $Y^{0.45}$ | 464 | 9.833 | 10.000 | no |
| 1e10 | $Y^{0.50}$ | 2154 | 0.978 | 1.000 | marginal |
| 1e12 | $Y^{0.45}$ | 1584 | 15.74 | 15.849 | no |
| 1e12 | $Y^{0.50}$ | 9999 | 0.9899 | 1.000 | marginal |
| 1e12 | $Y^{0.55}$ | 63095 | 0.0621 | 0.0631 | yes |

i.e. range$/\ell = Y/x_0^2 + O(1/\ell)$ — **the band coordinate $n=\lfloor Y/x^2\rfloor$ of section
278.** On the counted side of the hyperbola $x\le\sqrt Y$, so $Y/x^2\ge1$ and the swap never
shortens anything; it shortens only for $x>\sqrt Y$, the mirror region that the hull's own symmetry
already excludes. **The transpose is Dirichlet's hyperbola trick, and it is neutral exactly where we
stand.** The class-number instance $u=1$ and the band's own pieces are the same fixed point, and
the band's defining condition puts it there — not an accident of one instance.

**5. Correction to my own pre-held-out verdict.** The registered clause P8 held exactly — the
ladder's $u=\alpha\ell$ equals $Y^{-1/6}$ to ratio 1.0000 at 1e8/1e10/1e12 — but the gloss I wrote
on it in `VERDICT_BEFORE_HELDOUT.txt`, that this puts the pieces "deep in the contracting region"
with per-piece cost $\alpha\ell^2=(Y/x)^{1/3}$, is **wrong**: $u$ ignores the linear term, which
dominates the range (item 4). The pieces are not full periods, but they sit at range-ratio
$\approx1$, the same neutral point as the class number. The verdict file is left as written.

**6. Reconciliation with Landsberg–Schaar.** The Gauss-sum family *is* closed under duality:
the swap sends modulus $q\mapsto 2am$ with a length that does not depend on $N$, so it contracts
geometrically and a single harmonic is polylog. The floor needs $M$ harmonics, and section 286
measured $M\approx\ell/5$, exponent $1$ in $\ell$; so assembling the floor from exact exponential
sums costs $\Theta(\ell)\cdot\mathrm{polylog}$, no better than its $\ell$ floors. The exponential
version is bounded because its dual length is set by the *frequency*; the floor version is not
because its dual length is set by the *range*. (Landsberg–Schaar, Dedekind–Rademacher, Barvinok:
**recall only** — `references/` holds Bourgain–Watt and Li–Yang.)

**7. Verdict.** Idea 19 resolves as: *the reciprocity exists with $O(1)$ terms and is exact, but it
is an involution — one swap, cost $\min(N,\text{range})$, and no recursion.* The quantity that
refuses to contract is the modulus $q$, equivalently the period, equivalently (at the kernel) the
class group. Idea 19 is dead as an algorithm and alive as a structure theorem.

**Failed clauses.** P4 as registered demanded $|X-(N-1)|\le2$ on *every* instance; it failed on
29 % of 500 random instances (worst $-21$), because the deficit is $q/(2(N-1))$, which is large when
the region is a thin sliver. The relative form holds (98.6 % above 0.9) and the involution reading
is unchanged — but the registered clause was wrong as stated and is recorded as failed. **P5 was
not an independent test**: the stage-2 modulus is $q$ *by construction* in the derivation, and the
code recorded 1.0 for that reason, so the clause carries no evidential weight beyond item 1's
600 exact checks. P1, P2 (median relative deviation 0.0048, 100 % within 5 %), P3, P6 (100 % of
$u\le1/4$ instances have $Y<N$), P7 and the held-out P9 held.

**Owed.** The cost $\min(N,\text{range})$ is an upper bound from one swap; I did not look for a
*two*-parameter reduction (simultaneous reduction of $a$ and $q$ against the range), which is where
a reciprocity could still hide.
