# h235 — idea 8: shear the tilted count into a lattice count

Registered 00:54:56 UTC 27 Dec 2026 (`PREDICTION.txt`), addendum 00:58:34 UTC (`PREDICTION2.txt`), run 01:02 UTC.
Reference minimiser `../h210/safe.py`; my own minimiser agrees with it on **0 differing columns** and
max|a - a_safe| = 3.6e-15 at 1e8 (P2).

## Verdict

**Disproved as a route to 48, and priced by one identity.** A shear is a *linear* map, so it cannot change
$f''=2Y/x^3$: what it removes is the first derivative, and the obstruction has always been the second. The
curvature a single shear can expose across one minimiser cell is

$$D(k)\;=\;\gamma\,\ell(k)^2\;\le\;\frac{1.21}{u^2},\qquad u:=k\gamma^{1/6},$$

so on the narrow part ($u>0.44$, section 234) it never exceeds $1.21/0.44^2=6.25$ lattice units, and on the
bulk of the mass ($u\asymp\gamma^{-1/6}$) it is $\asymp\gamma^{1/3}\ll1$. Bounded curvature buys a bounded
factor, never a power of $Y$. The band where curvature is visible at all ($u\le1$) carries a mass share
$0.874\,\gamma^{1/6}\asymp Y^{-1/12}$, derived and confirmed.

## What was proved

1. **The integer shear does no work (exact).** For $n\in\mathbb Z$, $(x,y)\mapsto(x,y-nx)$ is in
   $\mathrm{SL}_2(\mathbb Z)$, fixes every column, and $\alpha_x=\{Y/x\}=\{(Y-nx^2)/x\}$ because
   $nx^2\equiv0\pmod x$. `shear.py`: **0 failures of 100000** random $(Y,x,n)$, $Y\le10^{12}$, $|n|\le10^3$,
   in integer arithmetic; same run reconfirms $\{x\beta'_x\}=\alpha_x$ (0 of 100000).
2. **No global change of variables helps.** $V(Y)$ is a unimodular invariant of the lattice point set, so
   every $g\in\mathrm{SL}_2(\mathbb Z)$ applied globally returns the same problem; and for a local slope $p/q$
   with $q>1$ the unimodular map *mixes* $x$ and $y$, so it does not preserve the fibration by columns on
   which $V'$ is summed. Hence idea 8 must glue different $g$ on different cells, and all the content is in
   the glue. The most a shear can do is 206's reduction of each cell to a one-variable Bohr-set sawtooth.
3. **The cell law.** The cell of minimiser denominator $k$ has $\beta'$-width $2\gamma^{1/3}/k$ and
   $\mathrm d\beta'/\mathrm dx=2\gamma$, so $\ell(k)=\gamma^{-2/3}/k$ and $D=\gamma\ell^2=\gamma^{-1/3}/k^2=1/u^2$.
   Measured: median$(\ell k\gamma^{2/3})=0.577,0.568,0.565$ and max$(Du^2)=1.207,1.193,1.223$ at
   $Y=10^8,10^{10},10^{12}$ — the envelope constant is stable to 2 % over four decades.
4. **Curvature is visible iff $k\le\gamma^{-1/6}$.** Largest $k$ with $D\ge1$: **4, 6, 10** against
   $\gamma^{-1/6}=Y^{1/12}=4.64,6.81,10.0$; in scale-free units $u_{\max,\text{curved}}=1.042,1.017,1.043$
   (held out at $10^{12}$, registered $1.01\pm0.05$).
5. **The narrow cut lies inside the curved band.** Narrow is $u>0.44$, curved is $u\le1$: the *same scale*
   $\gamma^{-1/6}$, constants 0.44 and 1. So the band $0.44<u\le1$ is narrow **and** curved — the only place
   idea 8 is not empty — and there $D\in[1,6.25]$: bounded.
6. **The price of that band.** share $=\sum_{k\le\gamma^{-1/6}}\varphi(k)/k\big/\sum_{k\le K_0}\varphi(k)/k
   \to\gamma^{-1/6}/K_0=0.874\,\gamma^{1/6}$. `law.py`: derived 0.2253, 0.1541, 0.1056 against measured
   0.2673, 0.1755, 0.1163 (ratio 1.186, 1.139, 1.101 $\to1$); measured decay exponent $-0.0904$, $-0.0823$
   after removing the ratio's drift, against the derived $-1/12=-0.0833$.
7. **The glue cost, exactly.** A single shear's error on a forced stretch of length $L$ is $\gamma L^3/12$
   (the tangent remainder $\int f''(x-x_m)^2/2$): exponent $2.954$ in $L$ for $L\ge64$ and ratio to
   $\gamma L^3/6$ equal to $0.502$ at $L=512$. Hence a single shear beats the trivial bound out to
   $L<\sqrt{12}\,\gamma^{-1/2}$ and no further — the curvature scale, with constant $\sqrt{12}$.

## Registered scorecard

| clause | predicted | measured | |
|---|---|---|---|
| P1 shear identity | 0 of 100000 | 0, 0 | hold |
| P2 vs `h210/safe.py` | 0 differing columns | 0, max\|Δa\| 3.6e-15 | hold |
| P3 mean $\ell_s/K_0$ | [0.15, 0.8] | 1.680, 1.669, 1.661 | **FAIL** |
| P3 median $\ell_sk/K_0^2$ | [0.1, 1.2] | 0.4323, 0.4322, 0.4293 | hold |
| P4 median $D_sK_0$ | $0.2\pm0.15$ (range [0.05,2]) | 0.677, 0.615, 0.587 | **FAIL** (in range) |
| P4 frac $D_s\ge1$ | < 0.02 | 0.0722, 0.0300, 0.0131 | **FAIL** at $10^8,10^{10}$ |
| P5 every $D_s\ge1$ has $k\le3\sqrt{K_0}$ | yes | max $k$ = 4, 6, 10 vs 14.9, 21.8, 32 | hold |
| P5 column / mass share | < 0.05 / < 0.08 | 0.331, 0.222, 0.152 / 0.267, 0.176, 0.116 | **FAIL** |
| P6 stretches$/Y^{1/3}$ | [0.3, 3.0] | 0.5201, 0.5235, 0.5258 | hold |
| P7 exponent in $L$ | $3.0\pm0.4$ | 2.954 | hold |
| P7 ratio at $L=512$ | [0.2, 5] | 0.502 (= exactly 1/2) | hold |
| **P8 held out** median $D_sK_0$ | $10^{10}$ value $\pm25\%$ | 0.587 vs 0.615 | hold |
| P8 frac $D_s\ge1<0.02$ | yes | 0.0131 | hold |
| P8 mean $\ell_s/K_0$ within 20 % | yes | 1.661 vs 1.669 | hold |
| P8 stretches$/Y^{1/3}$ | [0.3, 3.0] | 0.5258 | hold |
| **Q1 held out** $u_{\max,\text{curved}}$ | $1.01\pm0.05$ | 1.0431 ± 0.0066 | hold |
| Q2 mass share curved | $0.116\pm0.015$ | 0.1153 ± 0.0006 | hold (3 digits) |
| Q3 curved ∧ narrow share | $0.070\pm0.012$ | 0.0669 ± 0.0005 | hold |
| Q4 narrow mass share | [0.92, 0.95] | 0.9420 ± 0.0002 | hold |
| Q5 flat ∧ resolved share | < 0.015 | 0.0096 | hold |
| Q6 = P7 | see above | see above | hold |

Four registered clauses failed, all in the direction that kept idea 8 alive longer than I expected (the
stretch-length distribution is heavy-tailed: mean $\ell_s=1.67K_0$ against median $0.43K_0^2/k$, because small
$k$ gives long cells). P8 was registered for 40 random $Y$ at $10^{12}$ and run on 12 — the per-$Y$ spread is
tiny (5400 stretches per $Y$), but the deviation from the registration is noted.

## Cross-tabulation (mass share, top octave)

| | curved $D_s\ge1$ | flat $D_s<1$ |
|---|---|---|
| narrow $u>0.44$ | 0.1601 / 0.1058 / **0.0669** | 0.7196 / 0.8115 / **0.8751** |
| resolved $u\le0.44$ | 0.1060 / 0.0701 / **0.0484** | 0.0143 / 0.0126 / **0.0096** |

at $Y=10^8/10^{10}/10^{12}$ (40, 20, 8 random $Y$ on a 20 % window). The flat ∧ narrow cell — where sections
234–276 live — rises to 1, and it is exactly where no lattice-count theorem can act.

## What this leaves open

- The live lemma is **not** "Huxley on a sheared cell": on the narrow curved band $D\le6.25$, so exponent
  pairs there give a constant factor. To attack 48 geometrically one would need cells on which the arc bends
  by $\to\infty$ *and* which carry a positive share — items 3 and 6 above show the two are incompatible,
  since $D=1/u^2$ and the share is $\asymp\gamma^{1/6}$.
- Owed: the envelope constant 1.21 in $D\le1.21/u^2$ is measured, not derived (it is the distribution of how
  far off-centre the cell's fraction is approached).
- Unchanged from 276: 48 still needs a non-coefficient-blind input.

Files: `PREDICTION.txt`, `PREDICTION2.txt`, `REGISTERED.sha256`, `shear.py` + `shear.json`,
`cells.py` + `c8/c10/c12.json`, `cross.py` + `x8/x10/x12.json`, `nonconv.py` + `nc_8.json`,
`law.py` + `law.json`.
