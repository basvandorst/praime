# h214 — idea 7: effective equidistribution on the modular surface

Registered 15:07:30 UTC 26 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); runs 15:08–15:22 UTC.
Scripts: [`jet.py`](jet.py), [`orbit.py`](orbit.py), [`split.py`](split.py), [`ident.py`](ident.py),
[`dens.py`](dens.py). Data: `orbit.json`, `split_100000000.json`, `split_10000000000.json`,
`ident.json`, `dens.json`.

**Verdict: blocked — and the obstruction is not the one idea 7 names.** No Diophantine condition on $Y$
is needed, the indicator's regularity costs a constant and not a power, and the main term is certified
numerically to $5\cdot10^{-6}$. The route fails on the discrete sampling of the fine coordinate, whose
freezing length is **less than one column**.

## 0. Setting and implementation

Top octave $x \in (\lfloor\sqrt Y\rfloor/2, \lfloor\sqrt Y\rfloor]$, all fractional parts exact in
integers: $\alpha_x = (Y \bmod x)/x$, $\beta'_x = (Y \bmod x^2)/x^2$, $\gamma_x = Y/x^3$,
$b_x = \min_{k\ge1}(k^2\gamma_x + \|k\beta'_x\|)$, $\mathrm{ind}_x = \mathbf 1[\alpha_x \ge 1-b_x]$,
$\mu = \sum_x b_x$. Write $y := \gamma^{1/3} = Y^{1/3}/x = 1.1447/K_0(x)$ (the height),
$s := \beta'$ (the horocycle parameter), $w := (1-\alpha)/\gamma^{1/3}$ (the rescaled fine
coordinate), $F := b/\gamma^{1/3}$, so the vertex event is $w \le F$.

Implementation validated against h210's `safe.py` (the reference after 253 item 5): at $Y = 10^8$ on the
octave, $\max|b - (1-a)| = 3.3\cdot10^{-15}$, **zero** indicator differences, $V' = 206$,
$\mu = 222.852$, $\mu/Y^{1/3} = 0.4801$ (256 gives $0.47$–$0.49$). Per the protocol of 256 the
measurements below use random $Y$, detrend the $Y^{1/3}$ drift, and quote standard errors.

## 1. The coordinate identity is a one-line theorem, not a numerical coincidence (P1, holds)

$x \mid x^2$, so $Y \bmod x^2 \equiv Y \pmod x$ and therefore

$$\{x\beta'_x\} = \Big\{\frac{Y \bmod x^2}{x}\Big\} = \frac{(Y \bmod x^2)\bmod x}{x} = \frac{Y\bmod x}{x} = \alpha_x .$$

Checked bit for bit over both octaves (`orbit.py`: `ident_int` true at $10^8$ and $10^{10}$); 253's
residual $3.9\cdot10^{-12}$ is float error alone (mine: $8.3\cdot10^{-13}$ at $10^8$,
$1.1\cdot10^{-11}$ at $10^{10}$).

## 2. The orbit piece, exactly (P2, two clauses fail, and the failure is the structure)

With $g_t = \mathrm{diag}(e^{-t}, e^{t})$, $e^{-t_x} = y_x$, and $u(s) = \binom{1\ \ 0}{s\ \ 1}$, put
$\Lambda_x = u(\beta'_x)\,g_{t_x}\mathbb Z^2$. The points $(k, k\beta'-m)$ become
$(y k,\ y^{-1}\|k\beta'\|)$, and since $k^2\gamma = (yk)^2 y$ and $\|k\beta'\| = (y^{-1}\|k\beta'\|)\,y$,

$$b_x = \gamma_x^{1/3}\,F(\Lambda_x), \qquad F(\Lambda) = \min_{(\xi,\zeta)\in\Lambda,\ \xi>0}\ (\xi^2 + |\zeta|),$$

a fixed function on $\mathrm{SL}(2,\mathbb Z)\backslash\mathrm{SL}(2,\mathbb R)$. So the band block is a
curve $x \mapsto u(\beta'_x)g_{t_x}$ with the vertex event $w_x \le F(\Lambda_x)$ in the space of
**affine** lattices, the test function being an $O(1)$-scale function of $(\Lambda, w)$.

Measured shape (`orbit.json`): $\beta'$ sweeps monotonically, $Y/x^2$ running $3.9984 \to 1$, in steps
equal to $2\gamma_x$ to $2\cdot10^{-4}$ relative (`step_over_2gamma` $= 0.9998, 0.99998$), with
$\max/\min$ step $= 7.992, 7.999$ (i.e. $2^3$, the cube of the octave). Height: $y$ from $0.0928$ to
$0.0464$ at $10^8$ ($K_0$ from $12.33$ to $24.66$), $0.0431$ to $0.0215$ at $10^{10}$ ($26.57$ to
$53.13$).

**Registered clause that fails (i): wraps.** I predicted $3$; measured $2$ at both $Y$. Both test values
are perfect squares, so the third unit decrease of $Y/x^2$ lands exactly on the last column
($\beta' = 0$ at $x = \sqrt Y$). The circle is covered $2.9984$ times; the substance holds, the count
does not.

**Registered clause that fails (ii), and it is the real structure: the horocycle parameter is *not*
equidistributed.** Predicted $D^{\ast}(\beta') \le 0.01$ at $10^8$ and $\le 0.002$ at $10^{10}$;
measured $\mathbf{0.10401, 0.10360}$ — the same constant at both $Y$, and at $3\cdot10^9$ and
$7\cdot10^8$ too ($0.103594, 0.103670$). Derived cause (`dens.py`): pass $j$ of the sweep covers
$\beta' = Y/x^2 - j$ over $x \in (\sqrt{Y/(j+1)}, \sqrt{Y/j}]$ with $|dx/d\beta'| = x^3/(2Y)$, so the
sampling density over the circle is

$$\rho(u) \ \propto\ \sum_{j=1}^{3}(j+u)^{-3/2},$$

**free of $Y$**: $\rho(0)/\rho(1) = 2.3040$ and the induced star discrepancy is
$D^{\ast} = \mathbf{0.103557}$, against the measured $0.10360$ — four digits. So the piece is not a
closed horocycle traversed uniformly; it is a $Y$-independent weighted cover of the circle, and its
parameter carries an $O(1)$ discrepancy that no limit $Y \to \infty$ removes.

## 3. The main term is certified, and the discrepancy of §2 does not reach it (P3, holds in full)

$200$ random $Y$ in $[10^8, 1.02\cdot10^8]$ and $120$ in $[10^{10}, 1.02\cdot10^{10}]$
(`split_*.json`):

| | $Y = 10^8$ | $Y = 10^{10}$ |
|---|---|---|
| $\mu/Y^{1/3}$ | $0.4801495 \pm 0.0000215$ | $0.4800534 \pm 0.0000023$ |
| mean$(V'-\mu)$ | $+0.0127$ ($t = 0.032$) | $-0.0321$ ($t = -0.027$) |
| $v = \mathrm{Var}(V')/\mu$ | $0.1407 \pm 0.0141$ | $0.1645 \pm 0.0214$ |
| $\mathrm{sd}(V')/\mu$ | $0.02511$ | $0.01260$ |
| $\mathrm{sd}(\mu)/\mu$ | $4.47\cdot10^{-5}$ | $4.80\cdot10^{-6}$ |

Three readings. (a) **$\mu = \sum_x b_x$ is unbiased**: $|t| \le 0.04$ on both decades, so the
uniformised (continuous) count — which is exactly what an equidistribution theorem for the curve
delivers — is the main term with no correction. (b) **It is $560\times$ and $2600\times$ steadier than
$V'$** ($\mathrm{sd}(\mu)/\mathrm{sd}(V') = 0.00178, 0.00038$), and its constant repeats across two
decades to $2\cdot10^{-4}$: $0.48015$ against $0.48005$. The $O(1)$ parameter discrepancy of §2 is
therefore harmless — it is a $Y$-free reweighting that the constant already contains. (c) $v$ agrees
with 253 ($0.1604 \pm 0.0011$) and 256 ($0.1572 \pm 0.0019$) within $1.2\sigma$, and
$\mathrm{sd}(V')/\mu$ halves between the decades ($0.502$ against $10^{-1/3} = 0.4642$, $8$ %),
confirming the $Y^{-1/6}$ law.

## 4. Regularity costs a constant, not a power (P4, holds)

Replacing $\mathbf 1[w \le F]$ by a trapezoid of width $\delta$ **in $w$** (i.e. $\delta\gamma^{1/3}$ in
$\alpha$) moves the count by $|V'_\delta - V'|/\mu = 0.0113, 0.0178, 0.0233$ at $10^8$ and
$0.0054, 0.0082, 0.0110$ at $10^{10}$ for $\delta = 0.1, 0.25, 0.5$ — all below the registered
$0.75\delta$, and falling with $Y$. The rescaling $w = (1-\alpha)/\gamma^{1/3}$ *is* the unfolding to
the affine-lattice space, so the test function's jump sits at scale $O(1)$ there, not at scale $1/K_0$:
its Sobolev norms are $O(\delta^{-k})$ with $\delta$ an absolute constant. **The indicator is not the
obstruction.**

## 5. The rate needed is any $o(1)$ — the most permissive target in the programme (P5, numeric clause
fails by my own slip, conclusion strengthened)

256 needs a saving of $\omega(\log K_0)$, i.e. relative $o(1)$. A closed-horocycle rate $y^{1/2-\varepsilon}$
with $y \asymp Y^{-1/6}$ is $Y^{-1/12+\varepsilon}$, which is $o(1)$: **any fixed power rate for the
discrete sum would close 48 outright, with $Y^{1/12}$ to spare.** My registered P5 put
$Y^{-1/12} = 0.0215$ at $10^8$; it is $0.2154$ (a factor-$10$ arithmetic slip), so the clause
"within a factor $1.3$" fails. Corrected: mean $|V'-\mu|/\mu = 0.01975$ at $10^8$ against the rate
$0.2154$, and $0.01000$ at $10^{10}$ against $0.1468$ — **the truth is $10.9\times$ and $14.7\times$
below the rate**, so the rate is not the binding constraint anywhere.

## 6. Where it actually breaks: the fine coordinate's freezing length is under one column (P6)

The $x$-sum is not a Riemann sum for the curve's average. Per column the parameter moves
$\Delta\beta' = 2\gamma = 2y^3$ while the Kronecker phase $x\beta'$ moves

$$x\,\Delta\beta' = \frac{Y(2x+1)}{x(x+1)^2} \approx \frac{2Y}{x^2} \in [2, 8] \quad\text{on the top octave, at every } Y$$

(measured: $5001 \times 1.5986\cdot10^{-3} = 7.995$ at the foot, $2.000$ at the top). **To freeze $\beta'$
one needs $x\Delta\beta' \ll 1$, i.e. a run of $1/8$ to $1/2$ of a column**: the fine coordinate
advances two to eight full cycles per step. So the sequence is not a Kronecker sequence along the
horocycle in any approximate sense, and the "Kronecker along a closed horocycle" framing
(Marklof–Strömbergsson) does not apply, independently of any Diophantine hypothesis.

Consistently, within one resolution cell of the parameter (an $s$-interval of length $y$, holding
$1/(2y_{\rm mid}^2) = 130.6$ columns at $10^8$ and $606.0$ at $10^{10}$ — my registered $Y^{1/3}/2$
evaluated $y$ at the band top instead of mid-block, so that clause fails while the measurement matches
$1/(2y_{\rm mid}^2)$ exactly) the rescaled $w$ fills its range $[0, 1/y]$ with star discrepancy
$0.0888$ and $0.1025$: the per-cell sum is not a smooth function of the cell's horocycle point.

## 7. What the framing leaves behind, as a proved identity

For $\alpha, b \in [0,1)$: $\mathbf 1[\alpha \ge 1-b] = \lfloor \alpha + b\rfloor$, hence
$\mathbf 1[\alpha \ge 1-b] - b = \psi(\alpha) - \psi(\alpha+b)$ with $\psi(t) = \{t\} - 1/2$, so

$$V'(Y) - \sum_x b_x \ =\ \sum_x \big[\psi(\alpha_x) - \psi(\alpha_x + b_x)\big] \qquad\text{(exact)},$$

checked to $1.8\cdot10^{-14}$ at $10^8$ and $1.9\cdot10^{-13}$ at $10^{10}$ (`ident.json`). So the
homogeneous-space route delivers §3's main term and leaves exactly the sawtooth difference of sections
234–255 — the same object, re-coordinatised.

**But the identity says more than that, and it is new here: the defect is a *small difference of two
large* sawtooth sums.** At $10^8$, $\sum\psi(\alpha_x) = -66.694$ and $\sum\psi(\alpha_x+b_x) = -49.842$,
difference $-16.852$; at $10^{10}$, $-91.151$ and $-91.921$, difference $\mathbf{0.770}$ — a factor
$118$ below either term. The shift $b_x \asymp y \asymp 1/K_0$ is short, so the defect is a short-shift
difference of the classical divisor sawtooth $\sum_x \psi(Y/x)$ with its own tilt, and the cancellation
between them is where the $Y^{-1/6}$ truth lives.

## 8. The literature question (marked **recall**; the repo holds nothing on this)

`grep` over `references/` returns no hit for horocycle, Strömbergsson, Marklof, Ratner, Elkies or
Flaminio, and Bourgain–Watt and Li–Yang contain none of it. The following is recall and should be
checked against the sources before any of it is quoted as fact:

| theorem (recall) | rate | test function | base point |
|---|---|---|---|
| Sarnak 1981, closed horocycle | $y^{1/2-\varepsilon}$ | smooth, Sobolev | **none** — the closed horocycle is canonical |
| Strömbergsson, horocycle pieces / effective Ratner for $\mathrm{SL}(2,\mathbb R)\ltimes\mathbb R^2$ | power, explicit | smooth | **Diophantine condition on the base point** |
| Marklof–Strömbergsson 2003, Kronecker along closed horocycles | — | smooth | condition on the Kronecker modulus |
| Flaminio–Forni 2003, invariant distributions | expansion in the Casimir spectrum | smooth | any, exponents spectral |
| Elkies–McMullen 2004, $\sqrt n \bmod 1$ | not effective | — | a specific non-closed horocycle |

Read against §§2–6: the **parameter** needs no Diophantine input (Sarnak's setting, §2) and its rate
would be ample (§5); the **affine/Kronecker** theorems are the ones that carry Diophantine hypotheses,
and they are also the ones whose hypotheses §6 refutes outright — not because $Y$ is non-generic, but
because the step exceeds the period. **So idea 7's stated killer ("effective theorems need a Diophantine
condition on $Y$, which is the almost-every-$Y$ statement we have") is wrong as stated.** The
almost-every-$Y$ statement is not what these theorems would require here; what they require is a slow
fine coordinate, which no choice of $Y$ supplies.

## 9. Registered scoring, honestly

- **P1 holds**, and is strengthened to an exact integer identity.
- **P2**: step clauses hold ($0.9998$, $7.99 = 2^3$); the wrap clause fails ($2$, not $3$ — perfect-square
  $Y$); the discrepancy clause **fails by a factor $10$–$50$**, and the failure is the finding of §2
  (a $Y$-free sampling density, $D^{\ast} = 0.1036$ derived against $0.10360$ measured).
- **P3 holds in full**, with the main term's own stability ($4.5\cdot10^{-5}$, $4.8\cdot10^{-6}$) as a
  bonus not registered.
- **P4 holds** on all six values.
- **P5**: the conclusion holds and is strengthened; **the numeric clause fails through my own
  arithmetic** ($Y^{-1/12} = 0.2154$, not $0.0215$, at $10^8$).
- **P6**: the $D_w$ clause holds ($0.089, 0.103 \ge 0.05$); the per-cell clause fails as registered
  because I evaluated $1/(2y^2)$ at the band top, and the measurement matches it at mid-block exactly.
- **The registered verdict rule is met**: blocked, with the obstruction relocated from Diophantine
  genericity to discrete sampling, and the main term certified free.

## 10. Next attack

§7 is the lever: the defect is a *short-shift difference* $\sum_x[\psi(\alpha_x) - \psi(\alpha_x+b_x)]$
whose two halves agree to a factor $118$ at $10^{10}$ while each is $\asymp Y^{1/6}$ or larger. On the
Fourier side the differenced kernel is $\sum_m m^{-1}(1 - e(mb_x))\,e(m\alpha_x)$, with coefficients
$\asymp \min(1/m,\ b_x)$. **This is not by itself a gain**: the mass below $m \asymp 1/b_x \asymp K_0$ is
$b_x\cdot(1/b_x) = O(1)$ and the tail contributes a logarithm, so the $\ell^1$ accounting reproduces
256's $0.189\ln K_0$ rather than beating it — any claim otherwise should be checked against 256 first.
What is new is the *shape*: the low harmonics are damped by $mb_x$ instead of carrying $1/m$, and 255's
side finding is that $r = 1$ is the only harmonic with a real van der Corput saving ($13$–$26\times$
smaller than $r \ge 2$). The differenced form weights precisely that end, whereas 255's Vaaler route was
forced to $R \gg K_0$ at the other end. Worth one registered test: the per-$m$ mass of the differenced
kernel against the per-$r$ harmonics of 255, to see whether the damping and the saving overlap or merely
trade. Second, cheaper and independent: certify §3's constant $0.480053$ as a theorem — it is $\int F$
against the $Y$-free density $\rho$ of §2, an integral over the space of lattices with no arithmetic in
it, and §3 already pins it to $2\cdot10^{-4}$ across two decades.
