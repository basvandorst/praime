# h237 — idea 10: quantitative Oppenheim

Registered 01:07:07 UTC 27 Dec 2026 (`PREDICTION.txt`), run 01:10 UTC. Minimiser checked against
`../h210/safe.py`: **0 differing columns**, max|a − a_safe| = 3.6e−15.

## Verdict

**Disproved, and for a reason that comes before its own stated killer: the object is never an indefinite
quadratic form in three or more variables.** Oppenheim, Eskin–Margulis–Mozes and Margulis–Mohammadi are
statements about indefinite *quadratic* forms in $n\ge3$ variables. Ours is linear in two variables at fixed
$x$ and cubic in four when $x$ varies; there is no stage in between. The "uniform over a compact set of
forms" clause the idea leans on is therefore moot — and would fail anyway, since the box has eccentricity
$0.874\,Y^{1/3}$.

## What was proved

1. **The identification is exact.** With $n=\lfloor Y/x^2\rfloor$, $q=k$, $j$ the nearest integer to
   $q\beta'_x$ and $a=qn+j$,
   $$qY-ax^2 \;=\; q\,(Y\bmod x^2)-jx^2 \;=\; x^2\,(q\beta'_x-j),\qquad \frac{|qY-ax^2|}{x^2}=\|q\beta'_x\|,$$
   both as integer identities. `form.py`: **0 failures of 100000** random $(Y,x,k)$, $Y\le10^{12}$, for the
   identity and **0 of 100000** for $\|q\beta'\|=|qY-ax^2|/x^2$ as exact rationals. So idea 10's reading of
   the second term of $b_x$ is right.
2. **But it is not a form, and never a quadratic one.** $Yq$ has degree 1 and $ax^2$ degree 3, so
   $F(q,a,x)=Yq-ax^2$ is inhomogeneous; homogenising by $Y=w^2$ gives $w^2q-ax^2$, a **cubic in four
   variables**. At fixed $x$ the object is $kY-jx^2$, a **linear form in $(k,j)$** — the classical
   continued-fraction setting of $\beta'=Y/x^2$, which is exactly what sections 204–277 already use. No
   change of grouping produces an indefinite quadratic form in $\ge3$ variables, so EMM and
   Margulis–Mohammadi have nothing to act on.
3. **The box is not of bounded eccentricity.** Over the vertex events of the top octave,
   $\max(x)/\max(q)=1.111,\,1.029,\,0.993$ times $Y^{1/3}$ at $Y=10^8,10^{10},10^{12}$, converging to the
   derived $1/1.1447=0.8736$ ($\max x=\sqrt Y$, $\max q=K_0=1.1447Y^{1/6}$), fitted exponent $0.3216$
   against $1/3$. Also $\max|a|/Y^{1/6}=1.86,\,1.95,\,2.01$. Normalising that box to a ball costs
   $g_Y\in\mathrm{SL}_3(\mathbb R)$ diverging at rate $\tfrac13\log Y$, so no compactness is available even
   in the cubic coordinates.
4. **The window shrinks like a power.** median$(b_x)\,Y^{1/6}=0.95777,\,0.95729,\,0.95736$ and
   mean$(b_x)\,Y^{1/6}=0.96035,\,0.96011,\,0.96004$ against the derived
   $\mu/X=0.48Y^{1/3}/(\sqrt Y/2)=0.96\,Y^{-1/6}$ — three digits, constant over four decades. EMM's rate is
   for a fixed $\varepsilon$; ours is $\varepsilon\asymp Y^{-1/6}$.
5. **The stated killer is the recorded obstruction, and its mechanism needed correcting.** The exact zero
   set $ax^2=qY$ requires $qY/a$ to be a perfect square with root in the octave; it is **empty for 100 % of
   the 42 random $Y$ tested** at all three scales (predicted $\ge90\%$). So the rational-form degeneracy
   does not enter through zeros at all. It enters through near-zeros, i.e. through $\gcd(x^2,Y)$ being
   large — the band-divisor set of Lemma E1, already recorded in section 204. Idea 10's killer is confirmed
   as the same obstruction, not a new one, with the mechanism changed from "zeros of a rational form" to
   "near-zeros indexed by band divisors".

## Registered scorecard

| clause | predicted | measured | |
|---|---|---|---|
| R1 identity, both parts | 0 of 100000 | 0, 0 | hold |
| R2 vs `h210/safe.py` | 0 differing columns | 0, max\|Δa\| 3.6e−15 | hold |
| R3 ecc$/Y^{1/3}$ | [0.3, 1.5] | 1.111, 1.029, 0.993 | hold |
| R3 fitted exponent | $1/3\pm0.03$ | 0.3216 | hold |
| R4 median $b\,Y^{1/6}$ | [0.4, 1.2], constant to 10 % | 0.95777, 0.95729, 0.95736 | hold (0.05 ‰) |
| R5 zero-free fraction | $\ge0.9$ | 1.0, 1.0, 1.0 | hold |
| **R6 held out** ecc$/Y^{1/3}$ | within 20 % of $10^{10}$ | 0.993 vs 1.029 (3.5 %) | hold |
| R6 median $b\,Y^{1/6}$ | within 10 % of $10^{10}$ | 0.95736 vs 0.95729 | hold |
| R6 zero-free | $\ge0.9$ | 1.0 | hold |

No registered clause failed.

## What is left open

- Nothing in this direction: the frame is wrong by two independent counts (degree, eccentricity) and its own
  killer is a barrier we already have. Idea 10 is closed.
- Worth carrying forward: the constant $0.8736=1/1.1447$ turns up again as the box eccentricity, the same
  constant as h235's curvature-visible share $0.8736\,\gamma^{1/6}$ — both are $\gamma^{-1/6}/K_0$.

Files: `PREDICTION.txt`, `REGISTERED.sha256`, `form.py` + `form.json`, `aniso.py` + `a8/a10/a12.json`.
