# CHECKS6 — what revision 6 rebuilt, and what it only quotes

Every figure revision 6 **newly asserts** is rebuilt here in exact arithmetic
([`chk6.py`](chk6.py), output [`chk6.out`](chk6.out); [`im.py`](im.py), [`k1.py`](k1.py) for the two
numerical runs). Anything quoted from a section without rebuilding is labelled as that section's, in
the table at the end. **9 of 9 checks pass**; three of them are corrections to §350.

Convention followed from revision 4's lesson: `mpmath.nsum` is **not** used on a slowly decaying
positive tail — revision 4 got a spurious $2\cdot10^{-3}$ "finding" from exactly that, caught only
because two of its own runs disagreed with each other. Where a figure is numerical rather than
symbolic it is computed from integers (exact residues `(m*Y) % x`), not from floating `m*Y/x`.

---

## C1. K′ ⟹ K″ (exact)

Bounding each of the $M$ terms of a dyadic octave by $Y^{1/4+\varepsilon}$:

$$\sum_{m\sim M}|T_m|^2 \;\ll\; M\cdot Y^{1/2+2\varepsilon} \;\asymp\; M\,|N|\,Y^{2\varepsilon},
\qquad |N|\asymp Y^{1/2}.$$

So **K′ with exponent $\varepsilon$ gives K″ with exponent $2\varepsilon$**. Symbolically confirmed
(`chk6.py` C1). K″ is therefore implied by K′ and is strictly weaker: it permits individual $m$ to
exceed the floor by $\sqrt M$, where §353 measures the true excess as $\sqrt{\ln M}$ with constant
$1.19$–$1.33$ over nine $Y$. **PASS.**

## C2. K′ ⟹ Theorem N, and the $\varepsilon < 1/12$ threshold (re-verification of §351/CHECKS5 C1)

$\sum_{m\le M}|T_m|/(\pi m) \ll \pi^{-1}Y^{1/4+\varepsilon}\ln M$, and with $M$ polynomial in $Y$,

$$Y^{1/4+\varepsilon}\ln Y = o\bigl(Y^{1/3}\bigr) \iff \varepsilon < \tfrac13-\tfrac14 = \tfrac1{12}.$$

Reproduced in exact rationals. **PASS** — revision 5's correction of §347's existential form stands.

## C3. K″ ⟹ Theorem N, and **a threshold §350 does not state** — NEW

Per dyadic octave, Cauchy–Schwarz:

$$\sum_{m\sim M}\frac{|T_m|}{\pi m} \;\le\; \frac{1}{\pi M}\sqrt{M\sum_{m\sim M}|T_m|^2}
\;\ll\; \frac{1}{\pi}\sqrt{|N|\,Y^{\varepsilon}} \;\asymp\; Y^{1/4+\varepsilon/2},$$

and summing over $\asymp\log Y$ octaves gives $Y^{1/4+\varepsilon/2}\log Y$. Solving
$\tfrac14+\tfrac{\varepsilon}{2} = \tfrac13$ in exact rationals returns $\varepsilon = \tfrac16$, so

$$\textbf{K}''\ \text{implies Theorem N} \iff \varepsilon < \tfrac16 .$$

**K″ tolerates exactly twice the exponent K′ does** ($1/6$ against $1/12$; the ratio is exactly $2$ in
rationals), because the exponent enters through a square root. §350 states K″ with an unquantified
$Y^{\varepsilon}$, which is the same quantifier defect revision 5 corrected in §347's K′ — wide enough
to admit a case the conclusion cannot survive. Revision 6 states $\varepsilon$ universally. **PASS,
and recorded as a correction.**

## C4. The interval bound from the second-derivative test (exact), and its range in $m$

For $f(x) = mY/x$ on the interval $X < x \le 2X$ with $X \asymp \sqrt Y$, $|f''| \asymp mY^{-1/2}$:

| term | closed form | as a multiple of $Y^{1/4}$ |
|---|---|---|
| $X\,\lvert f''\rvert^{1/2}$ | $Y^{1/2}\cdot m^{1/2}Y^{-1/4}$ | $\sqrt m$ |
| $\lvert f''\rvert^{-1/2}$ | $m^{-1/2}Y^{1/4}$ | $1/\sqrt m$ |

giving $\ll(\sqrt m + 1/\sqrt m)Y^{1/4}$, symbolically confirmed. **The restriction $m = Y^{o(1)}$ in
revision 6's statement is necessary and not decorative**: $(\sqrt m + 1/\sqrt m)Y^{1/4} \le
Y^{1/4+\varepsilon}$ requires $m \le Y^{2\varepsilon}$. **PASS.**

Measured side, computed here from exact residues ([`im.py`](im.py)): $I_1/Y^{1/4} = 0.35396$ at
$10^{12}$ — reproducing §350's held-out value to all five digits — and $\mathbf{0.35368}$ at
$10^{14}$, a scale §350 did not use. With §350's $0.35768, 0.35564, 0.35485$ this makes **five
decades, stable to $1.0\%$**. **PASS.**

## C5. Horn (a): a display error in §350, and a dropped constant — NEW (two corrections)

Per passage the two van der Corput terms are $\lvert f''\rvert^{1/2}\ell$ and
$\lvert f''\rvert^{-1/2}$ with $|f''| \asymp 2mY^{-1/2}$ and $\ell = 2.06\,Y^{1/6}$; there are
$P = 0.447\,Y^{1/3}$ passages.

| | per passage | summed over $P$ |
|---|---|---|
| endpoint-free term | $2.9133\sqrt m\,Y^{-1/12}$ | $1.3022\sqrt m\,Y^{1/4}$ |
| endpoint term | $0.7071\,Y^{1/4}/\sqrt m$ | $0.3161\,Y^{7/12}/\sqrt m$ |

**(i) §350's displayed bound on $|T_m|$ pairs the *unsummed* first term with the *summed* second**
— it reads $2.93\sqrt m Y^{-1/12} + 0.316\,Y^{7/12}/\sqrt m$, but the first term summed over $P$
passages is $1.302\sqrt m\,Y^{1/4}$ (the exponent being $\tfrac13-\tfrac14+\tfrac16 = \tfrac14$).
Revision 6 states the consistently summed form. **The verdict is unaffected**: the endpoint term
dominates for $m < 0.2427\,Y^{1/3}$ (exact: $25Y^{1/3}/103$), which contains the whole range at issue.

**(ii) The threshold "exceeds the trivial $Y^{1/2}$ for all $m < Y^{1/6}$" drops its constant.**
Solving $0.3161\,Y^{7/12}/\sqrt m = Y^{1/2}$ in exact rationals gives

$$m < 0.0999\,Y^{1/6} \qquad (\text{exact } 199809\,Y^{1/6}/2000000),$$

not $Y^{1/6}$; at $m = Y^{1/6}$ the endpoint term is $0.316\,Y^{1/2} < Y^{1/2}$, so §350's claim is
false exactly at its own stated endpoint. The *same* constant $0.0999$ is kept correctly in §350's
other threshold ("reaches $Y^{1/4}$ only for $m\gtrsim0.1Y^{2/3}$", confirmed here as
$0.0999\,Y^{2/3}$), so this is a transcription slip, not an arithmetic one. Revision 6 states both
with the constant. **PASS with two corrections.**

## C6. The constant $1/\ln 2$, both directions in closed form

For $|T|$ Rayleigh with parameter $\sigma$: $\mathbb E|T|^2 = 2\sigma^2$ and median
$= \sigma\sqrt{2\ln2}$. Hence

- $\mathbb E|T|^2 = |N| \;\Rightarrow\;$ median $= \sqrt{\ln 2}\,\sqrt{|N|} = 0.8325546\sqrt{|N|}$
  — matching §353's $0.83255$ and its own control $0.8315$ ($0.1\%$);
- median $= \sqrt{|N|} \;\Rightarrow\; \mathbb E|T|^2 = |N|/\ln 2 = \mathbf{1.4426950}\,|N|$.

Both solved symbolically. So §347's "the harmonics sit on the floor" (a median statement) and K″'s
constant $\approx1.4$ (a mean-square statement) are **one measurement in two forms**. **PASS** — but
see the correction below, which is the more important half.

**Corrected by §355, which landed while this revision was drafting, and which corrects my own first
draft of §5.1d item 5.** I had written that the constant is therefore "a prediction, not an excess".
That is wrong. Expanding the square gives
$\sum_{m\le M}|T_m|^2 = M|N| + \sum_{x\ne x'}D_M(u_x-u_{x'})$, so **the diagonal alone is exactly
$M|N|$ and the null expectation of $R$ is $1$, not $1.4427$** — a genuinely random set has
off-diagonal zero and $R = 1$ exactly. The measured $1.4$ is a real **$+40\%$ off-diagonal
contribution**, bounded above by the $|N|/M \approx 50$ a clustered set would give. §350's Rayleigh
computation is true but is a **restatement of the measurement, not a mechanism**, and the same goes for
§353's "median $1.20\times$ the Rayleigh median". Revision 6 states it as an excess. **This check
passes as arithmetic and is superseded as an explanation.**

**And §354, landing in the same hour, locates the excess.** It is carried **entirely by cross-passage
pairs at separation $d^{\ast} \asymp Y^{1/6}$** (the Farey-cell scale), with
$d^{\ast}/\ell = 0.699, 0.751, 0.741, 0.761$ at four scales and same-passage pairs contributing
$-0.03$ to $+0.01$. So of the mechanisms available, short-range structure in $m$ (§353), divisibility
(§355) and the long passages are all refuted, and **only the question why $d^{\ast} = 0.74\,\ell$
remains**. Quoted as §354's, not rebuilt here.

## C7. The octave profile

§350's eleven shares at $10^{10}$ sum to $\mathbf{100.02\%}$ (arithmetic consistent). Share at
$m > 3$: $99.09\%$; at $m > 7$: $92.39\%$. So "$92$–$99\%$ of the weight sits at $m > m^{\ast}$" for
$m^{\ast} = 2$–$4$ is confirmed, and no single $m$ dominates. **PASS.** (Revision 6 writes
"$92$–$99\%$"; §350's text says $94$–$99\%$, which is within rounding of the $m>7$ end — the wider
range is the safer statement and is the one used.)

## C8. The large-sieve threshold: §350's $Y^{5/6}$ not reproduced — NEW (correction)

§350 item 5 reports $\delta^{-1}/|N|^2 = 2.218, 2.147, 0.399, 0.794$ at $10^8, 10^9, 10^{10},
10^{12}$, i.e. $\delta^{-1} \asymp |N|^2 \asymp Y$, and then states the useful threshold as
"$M \gtrsim Y^{5/6}$". Montgomery's inequality is useful for $M \gg \delta^{-1}$, so from §350's own
measured $\delta^{-1}\asymp Y$ the threshold is $M \gtrsim Y^{1-o(1)}$. I could not derive $Y^{5/6}$
from any reading of its own table ($Y^{5/6}/Y$ is $4.6\cdot10^{-2}$ to $1.0\cdot10^{-2}$ across its
four scales, so the two differ by orders). **Revision 6 states $Y^{1-o(1)}$, the figure I can
derive.** The verdict is unaffected and in fact *strengthened*: both figures are hopeless against the
$M = 2000$ at which the bound is measured to be lossy by $6.7\cdot10^4$–$9.8\cdot10^8$, with
$98$–$100\%$ of consecutive gaps below $1/M$. **PASS as a correction.** (§350's own owed item (v) also
notes Montgomery's inequality is used in its textbook form, cited from memory and not fetched — not at
§341's primary-source standard. Revision 6 repeats that caveat rather than removing it.)

## C9. Conjecture RL1's rate — NEW

Computed here ([`k1.py`](k1.py), greedy maximal-run partition, exact integer floors):

| $Y$ | $K_1$ | $\sum_{x\le A}\lVert Y/x^2\rVert$ | ratio | $K_1/\sqrt Y$ |
|---|---|---|---|---|
| $10^8$ | $2685$ | $2461.9$ | $1.0906$ | $0.2685$ |
| $10^{10}$ | $25\,856$ | $24\,669.6$ | $1.0481$ | $0.2586$ |
| $10^{12}$ | $251\,976$ | $246\,655.0$ | $\mathbf{1.0216}$ | $0.2520$ |

The first two rows reproduce §§340/345 exactly ($K_1 = 2685$ to the digit; $25\,856$ against §340's
$25\,855$, a one-off boundary convention). The third is new. **The excess over $1$ decays like a
power** — $0.0906, 0.0481, 0.0216$, consecutive ratios $0.531$ and $0.449$, against $100^{-1/8} =
0.5623$ and $100^{-1/6} = 0.4642$. **No exponent is claimed from two ratios** (this paper's own
repeated lesson, logged against §§338, 340, 344, 347 and nine briefs); what is established is that the
approach is a power and not a logarithm or a stall, which answers revision 5's "a limit whose rate is
unknown" without proving the limit. Revision 6 names the limit **Conjecture RL1** and states the rate
as measured. **PASS.**

---

## What revision 6 quotes without rebuilding

Labelled in the text as the originating section's, and **not** re-derived here:

- §350: the structure table of $N$ ($P/Y^{1/3}$, $\ell/Y^{1/6}$, $|f''|\ell^2$), the octave shares
  themselves, the $\delta^{-1}$ measurements, and $R_{\rm diag} = 1.417, 1.360, 1.404, 1.221$.
- §353: the replication table (medians, flatness, $|T_1|$, $\sup|T_m|$ constant, $W/Y^{1/3}$), the
  true/model ratio table, the phase fit ($0.0176$ against $0.2434$), and $\rho_m(1), \rho_m(2)$.
- §347: the $|T_m|$ medians, $m^{\ast}$, $S/G$, the weight-collapse figures, the block controls.
- §352: the $V/n^2$ measurements, the $|S_-|/\ell$ ratios, the $13.5\%$ family fraction, the
  uniformity and bulk-agreement checks.
- §354: Lemma PC's verification ($1.2\cdot10^{-13}$), the pigeonhole loss factor
  ($5\cdot10^{-7}$), $d^{\ast}/\ell$ and the cross-passage shares, and the ten-$Y$ range
  $1.26$–$1.52$.
- §355: the octave table across $M/|N|$, the digit-for-digit reproduction of §350's $R_{\rm cum}$,
  and the divisibility refutation.
- `passlib.py` and the harmonic runs were **not** rebuilt in this revision; §§350 and 353 each
  rebuilt them independently and both reproduce the published machinery figures exactly (npass $961$,
  narrow $956$, narrow net $-17.41970046697554$, narrow $\sum|B| = 636.5297847669748$), which is the
  strongest validation the paper has for that layer.

## Renderer

`rendercheck.py` (revision 5's left-to-right math-span scan, run on revision 6):
**0 table rows where math crosses a cell boundary** — revision 4's eight inherited bare pipes stay
fixed, and the tables added here (the true/model ratio table, the $I_m$ table, the per-passage/summed
table, the RL1 table) introduce none.
