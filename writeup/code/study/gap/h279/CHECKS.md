# Re-derivations for the barrier-paper revision (h279, 27 Dec 2026)

Every load-bearing number in [`PAPER_BARRIER_REV.md`](PAPER_BARRIER_REV.md) that could be recomputed
in minutes was recomputed here, from the definitions, not copied across from the section that first
reported it. Scripts: [`chk1.py`](chk1.py) (exact rationals and symbolic identities),
[`chk2.py`](chk2.py) (Theorem BR, the linearisation price and the residue congruence on real degree-2
pieces, exact integers and exact rationals). Run with
`(ulimit -v 1500000; timeout 600 nice /home/bas/praime/.venv/bin/python -I chk1.py)`.

## Checked and reproduced

| # | claim | source | result |
|---|---|---|---|
| 1 | Li's curvature law $=$ our output-size row: $(R+3)/(4R+6) = (d+3)/(2(2d+3))$ | §315 | **symbolic difference exactly $0$** — the same rational function, since $4R+6 = 2(2R+3)$; the nine-entry agreement is an identity, not a coincidence |
| 2 | the row $2/5, 5/14, 1/3, 7/22, 4/13, 3/10, 5/17, 11/38 \to 1/4$ | §§273, 276 | reproduced in exact rationals at $d = 1\ldots9$ ($d = 9$ is $2/7$) |
| 3 | $7/22 < 9/28 < 1/3$ | §315 | $0.318182 < 0.321429 < 0.333333$, exact comparison **true** |
| 4 | table exponent triangular, $h = T_R/(3T_R+1)$, $T_R = R(R+1)/2$ | §315 | $3/10, 6/19, 10/31, 15/46, 21/64, 28/85, 36/109$ at $R = 2\ldots8$, **increasing**; $R = 4$ gives Li's own $10/31$ |
| 5 | $R = 4$ is the unique integer optimum | §315 | $\max(\text{curvature},\text{table})$ is $1/3$ at $R = 3$, $\mathbf{10/31 = 0.322581}$ at $R = 4$, $15/46 = 0.326087$ at $R = 5$ — minimised at $R = 4$ |
| 6 | ND3: $\min_M[M+2A/M] = 2\sqrt2\,Y^{1/4}$ at $M^{\ast} = \sqrt2\,Y^{1/4}$ | §293 | symbolic, exact |
| 7 | Theorem SS fixed point $H^{\ast} = A/M^{\ast} = Y^{1/4}/\sqrt2$ | §314 | symbolic: $\sqrt2\,Y^{1/4}/2$, i.e. $0.707107\,Y^{1/4}$, and $M^{\ast}H^{\ast} = \sqrt Y$ exactly |
| 8 | the taper constant $\mathbb E|\mathrm{Shell}(A/M)|/\mathbb E|\mathrm{ND}(M)| = 1+\ln(M/2)$ | §314 | symbolic simplification of $(2H+2H\ln(A/2H))/(2A/M)$ at $H = A/M$ gives **exactly $\log(M/2)+1$** |
| 9 | Theorem BR: $R(S) = \Delta/2+E$, $\lvert E\rvert \le \lvert S\rvert/M$, and $\lvert E\rvert<1/2$ at $M \ge 4\sqrt\ell$ | §316 | own implementation from the definition, exact rationals: **0 failures of 12** pieces at $Y = 10^8$, $10^{10}$ and a random $Y = 6\,028\,279\,035$; max $\lvert E\rvert = 0.082$, every $\lvert E\rvert$ well inside its bound |
| 10 | $N_{\rm sub}/\ell = 2Mx_0/\ell^2 = 8\sqrt Y/x_0 \ge 8$ at $M = 4\sqrt\ell$ | §318 | reproduced at six $(Y,x_0)$: ratio of the two sides $1.0000$–$1.0021$, value $8.00$ at the band top and $16.0$, $32.1$ at $x_0 = A/2$, $A/4$ — **floor $8$ attained exactly at $x_0 = \sqrt Y$** |
| 11 | $(x_0+t)\,r_t \equiv Y\,t^3 \pmod{x_0^3}$ | §318 | **0 failures of 3600** $(Y,x_0,t)$ triples, own random seed; one line of algebra from $x_0^2-x_0t+t^2 = (x_0^3+t^3)/(x_0+t)$ |
| 12 | $\gamma\ell^3 = x_0$ as the degree-2 cut rule | §318 | used in 10 and consistent there to $0.2$ % |
| 13 | $\pi/\ln 2$ in Theorem S | §302 | $4.5323601418$ |
| 14 | $\zeta(2)/(2\pi^2) = 1/12$ | §276 | $0.0833333$ |
| 15 | Grover composition constant $2+\sqrt2$, and $0.525/2 = 0.2625$ | §306 | $3.4142135624$ and $0.2625$ |

## Not re-checked here, and why

- The **measured** quantities of §§312, 317, 320 (harmonic-count slopes with their bootstrap SEs, the
  bulk decay exponent $-0.5176\pm0.0596$, the fragment orders) need the full tilings and are cited to
  their sections; re-measuring them was out of scope for a drafting pass.
- Theorem SS's clause counts ($0$ of $2\,879\,964$, $0$ of $13\,032\,582$) and §316's Fourier and run
  statistics are cited, not reproduced.
- Proposition 7's class-number identity was re-verified by h234 on 156 pairs and is not repeated.
- Theorem S and Proposition R are short proofs with no numerical content beyond item 13.

## Claims in the existing paper that today's work contradicts

Listed in the revision's Corrections table. Two were **not** in the directive I was given and are
flagged here as the drafting pass's own findings:

1. **The paper's closing line (line 222) is now false in three of its four items and in its premise.**
   It reads: *"Recall, not verified here (no network; `references/` holds nothing on them): Hiary's
   theta algorithm and its degree, the complexity of class-number algorithms, Li's $N^{9/28}$ method,
   and the classical status of Proposition 7's identity."* Since §§313 and 315, `references/` holds
   `Li_2609.29949.pdf` and it has been read verbatim; Hiary's Theorem 1.1 was read at the source
   ($\varepsilon$-accurate, quadratic phases only, no exactness claim, which **confirms** §286's
   load-bearing distinction); the class-number exponents are corroborated twice. Only Coppersmith,
   Howgrave-Graham, Shanks and Hafner–McCurley remain genuinely unread. The revision replaces this
   line with a graded "limits" section.
2. **Line 172's bulk constant and flatness are wrong** (§320): $0.617\pm0.014$ should be
   $0.667\pm0.012$, because §276 divided one fork's $Q_b$ by another fork's $N_b,\ell_b$ across
   different samples, and "flat to $2.2$ %" should read $3.8$ % in one $Y$-window convention or
   $7.8$ % across all runs. No conclusion of §276 changes — it needs only that the bracket decays.

And the one in the directive that turned out to be **moot for this document**:

3. **The paper contains no factoring barrier to withdraw.** Checked by grep: the only mentions of
   factoring are line 3's descriptive "one method that factors integers near $Y$" — which §315
   *verified at the source*, with the correction that the factored interval is **centred on** the
   evaluation point rather than adjacent to it — and line 96's unrelated "batch factor". The barrier
   lived in the plan and in sections 142/184, not here. The revision therefore records the withdrawal
   (§294) in the Corrections table so that it cannot be reintroduced, rather than removing anything.

## The one qualification the revision adds on its own reading

§316's Theorem BR does not merely leave a hatch open: it **removes the stated justification for
Proposition 3's floor $C \ge 1/2$** above the balance point, because that justification is "the term
$\ell/M$ is the size of the output" and the output there is a single integer. The floor survives as an
*enumeration* floor and all the table's numbers are unaffected, but one sentence of Proposition 3 is
withdrawn, and the distinction is exactly where points 49 and 50 now rest. The directive listed
Theorem BR and the output-size point separately; joining them to Proposition 3 is this pass's reading
and should be refereed.

## Incidental observation, no claim

In item 9's twelve pieces, $\Delta < 0$ in all eight pieces at $Y = 10^8$ and $10^{10}$ and $\Delta
\ge 0$ in three of four at the random $Y$. Twelve pieces decide nothing, and §318 has shown the
apparent sign bias to be a clustering artefact; this is recorded only because it is the same direction
§316 saw, and anyone re-opening the question should start from §318 item 6 rather than from a fresh
small sample.
