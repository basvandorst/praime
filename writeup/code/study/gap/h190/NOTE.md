# h190: the rank-two second spacing problem (displaced stationary points)

Fork h190, loops 1161–1168, 26 Dec 2026. Inputs: GAP_25DEC.md sections 225, 227; gap/h185/NOTE.md, gap/h187/NOTE.md (whole). Scripts: `displace.py` (exact stationary points by root finding at 40 digits, fits of the dual data), `displace.json`; predictions in `PREDICTION.txt`, registered at 08:50:33 UTC (`REGISTERED.sha256`) before the run.

## 0. Result

The second spacing problem of the rank-two family is the rank-one problem **exactly in its data**, because the twist is a translation: with $f(x) = Y/x$ one has $Y/x^2 = -f^{\prime}(x)$, hence

$$hf(x) + R\,(Y/x^2) = hf(x - R/h) - \frac{R^2}{2h}f^{\prime\prime}(x) + O\!\Big(\frac{R^3}{h^2}f^{\prime\prime\prime}\Big)$$

(Taylor, proved). A translation of the phase moves every stationary point by $R/h$ and leaves the Taylor data at the stationary points (the dual-side quadratic and cubic coefficients, which carry the rational approximations of Huxley's resonance curves) unchanged; the correction $R^2f^{\prime\prime}/2h = R^2\gamma_x/h$ changes them only at second order in $e = R/(hx)$. Measured (registered, Y = $10^{12}$, $X = 10^6$, $h \le 5$, $|R| \le N^{\prime}/4$): relative change of $g^{\prime\prime}$ at the displaced stationary point fitted as $c_1e + c_2e^2$ with $c_1 = 0.0003$, $c_2 = -1.502$ (derived $-3/2$); of $g^{\prime\prime\prime}$: $c_1 = 0.0009$; the displacement law $\Delta x = R/h$ holds with relative error $\le 1.35$ % (P1 asked $< 1$ %: fails by the second-order term $\tfrac32e$, $e \le 0.0088$; P2, P3 hold). The second-order change is below Huxley's tolerance for the quadratic coordinate by a factor $5Y^{-1/6}\varepsilon^{-2}h^{-5/3}$ (Section 2): asymptotically invisible.

So nothing new has to be counted: the dual data of $(h, R, I)$ are the rank-one data of $h$ at the base point $x_I - R/h$. The price is a **degeneracy**: all $R$ whose displacements $R/h$ fall within one tolerance window of the base point share identical dual data. The window has width $0.57\,h^{2/3}X^{4/3}Y^{-1/3}$ in $R$, against the first-side cluster size $m_h = 0.9\,h^{1/3}X^{5/3}Y^{-2/3}$, so

$$D = 0.63\,h^{1/3}(Y/X)^{1/3} = 0.63\,h^{1/3}\,Y^{2/9 - \eta/3}$$

first-side clusters $(h, c, I)$ share one set of dual data (derived); $Y^{1/6}$ at the top of the band, $Y^{0.197}$ at $X = Y^{0.409}$. The number of distinct dual classes per $(h, I)$ is $4.4(X^2/Y)^{1/3}/(\varepsilon h^{2/3})$: $O(1/\varepsilon)$ at the top and a single class below $X = Y^{1/2}\varepsilon^{3/2}$. The rank-two second spacing count over the labels $(h, c, I)$ is therefore the rank-one count times $D^2 \times (\text{classes})^{-1}$-type multiplicities, i.e. inflated by a power of $Y$ at the level of labels; whether that power is paid depends on where in the method the degenerate labels are merged (Section 3). Three outcomes for the conditional range of h187 (formula of Section 4): merged with phases (as h185 Section 3 does on the first side): $\eta^{\ast} = 0.0757$; merged by Cauchy–Schwarz at the fourth-root stage, loss $D^{1/4}$: $\eta^{\ast} = 0.0439$ ($26$ % of the band, just above Bourgain's $0.0423$); loss $D^{1/2}$: $\eta^{\ast} = 0.0084$, useless. Label: the translation identity and the first-order invariance are proved; $D$ is derived; the three yields are conditional (recalled method, confidence $0.5$–$0.6$ on where the absolute values are taken).

## 1. The displacement (proved)

Stationary condition of $g = hY/x + RY/x^2$ against the integer frequency $\nu$: $\varphi(x) := hY/x^2 + 2RY/x^3 = \nu$. With $x_0 = \sqrt{hY/\nu}$ (the $R = 0$ point), $x = x_0(1 + u)$, $e = R/(hx_0)$ (so that $2R\gamma_0 = 2\nu e$ with $\gamma_0 = Y/x_0^3$):
$$\nu(1 - 2u + 3u^2) + 2\nu e(1 - 3u) = \nu \quad\Longrightarrow\quad u = e - \tfrac32e^2 + O(e^3),$$
i.e. $x_\nu(h, R) = x_0 + R/h - \tfrac32\,e\,(R/h) + O(e^2R/h)$. The stationary points of $(h, R)$ are those of $(h, 0)$ translated by $R/h$; their spacing is $1/g^{\prime\prime} = 1/(2h\gamma)$, so the configuration is periodic in $R$ with period $1/(2\gamma)$ (the first-side cluster period of h185/h187). Measured: $\max$ relative error of $\Delta x = R/h$ is $0.0135$ at $e = 0.0088$, consistent with $\tfrac32e$.

## 2. The dual data are invariant to first order (proved; measured)

$g^{\prime\prime}(x) = 2hY/x^3 + 6RY/x^4 = 2h\gamma_x(1 + 3e_x)$, $e_x = R/(hx)$. At $x = x_0(1 + u)$: $2h\gamma_0\big[(1+u)^{-3} + 3e(1+u)^{-4}\big] = 2h\gamma_0\big[1 - 3u + 6u^2 + 3e - 12eu + O(e^3)\big] = 2h\gamma_0\big[1 - \tfrac32e^2 + O(e^3)\big]$ after inserting $u = e - \tfrac32e^2$: the first order cancels. The same mechanism (the translation identity of Section 0) gives first-order cancellation for $g^{\prime\prime\prime}$ ($c_2 = -4.0$ measured). General reason: $g(x) = hf(x - R/h) - R^2\gamma_x/h + O(R^3f^{\prime\prime\prime}/h^2)$, a translate plus a correction whose derivatives are of relative size $e^2$: the dual data of the translate are those of the rank-one family at the translated point.

Tolerance. Huxley approximates the quadratic coefficient $h\gamma_IM^{\prime 2} = 0.6(hY/X)^{1/3}$ (h185 Section 1) to within $O(1)$, i.e. a relative tolerance $1.7(X/(hY))^{1/3}$; the second-order change $\tfrac32e^2 \le \tfrac32(R_{\max}/(hX))^2 = 9Y^{2/3}/(\varepsilon^2h^2X^2)\cdot X^{-0}$ with $R_{\max} = 2.5Y^{1/3}/\varepsilon$ at the top is $9Y^{-1/3}/(\varepsilon^2h^2)$; ratio change/tolerance $= 5.3\,Y^{-1/6}\varepsilon^{-2}h^{-5/3}$ (at $Y = 10^{12}$, $\varepsilon = 0.25$, $h = 1$: $0.85$; $\to 0$). Below the top the ratio is smaller. So within the method's resolution every $(h, R)$ has the rank-one dual data of $h$ at base point $x_I - R/h$.

## 3. The degeneracy $D$ and the three outcomes (derived; conditional)

Two members $(h, R)$, $(h, R^{\prime})$ on the same interval have distinguishable dual data iff the base points $x_I - R/h$, $x_I - R^{\prime}/h$ differ by more than the tolerance window in $x$: the quadratic datum $2h\gamma_x$ has logarithmic derivative $-3/x$, so the window is $\Delta x_{\rm tol} = (x/3)\cdot1.7(X/(hY))^{1/3} = 0.57\,X^{4/3}(hY)^{-1/3}$ (taking $x \approx X$), i.e. $\Delta R_{\rm tol} = h\Delta x_{\rm tol} = 0.57\,h^{2/3}X^{4/3}Y^{-1/3}$. Against the first-side cluster $m_h = 1/(2\gamma M_h^{\prime}) = 0.9\,h^{1/3}X^{5/3}Y^{-2/3}$:
$$D = \frac{\Delta R_{\rm tol}}{m_h} = 0.63\,h^{1/3}\Big(\frac YX\Big)^{1/3} = 0.63\,h^{1/3}Y^{2/9 - \eta/3}\quad(X = Y^{1/3 + \eta}),$$
and the number of dual classes per $(h, I)$ is $2R_{\max}/\Delta R_{\rm tol} = 4.4\,(X^2/Y)^{1/3}\varepsilon^{-1}h^{-2/3}$. Numbers at $Y = 10^{12}$, $X = 10^6$, $\varepsilon = 0.25$, $h = 1$: $\Delta R_{\rm tol} = 5.7\cdot10^3$, $m_1 = 91$ (h185), $D = 63$, classes $35$; at $h = N = 578$: $D = 525$, classes $0.5$ (one class).

The second spacing problem counts, across intervals, coincidences of dual data (rational approximations of the resonance-curve coefficients). With labels $(h, c, I)$, $c$ the first-side clusters, every rank-one coincidence between $(h, I)$ and $(h^{\prime}, I^{\prime})$ lifts to $D \times D^{\prime}$ label coincidences, and the labels inside one dual class coincide with each other identically ($D^2$ per class per interval against the diagonal $D$): a structural inflation by $D$ relative to the diagonal, i.e. a power of $Y$. Three ways to pay it:

(a) Merge before the absolute values. The members of a dual class differ only in their dual phase $g^{\ast}(\nu) = g_0^{\ast}(\nu) - \nu R/h + RL_I + R^2\gamma_I/h + \dots$ (the translation shifts the Legendre transform by $-\nu R/h$; the constant term carries $RL_I$). The merged weight $W^{\prime}(h, \text{class}, I) = \sum_{R \in \text{class}}w(h, R)\,e(RL_I - \nu R/h + R^2\gamma_I/h)$ has mean square $\sum_{R \in \text{class}}|w(h,R)|^2$ over the intervals of the block, by the same Parseval-along-the-sweep argument as h185 Section 3 ($L_I$ sweeps $\ge 0.75$ of a period; the dual frequency $\nu$ adds a second decorrelating phase when $h\gamma M^{\prime} > 1$). If the method admits interval-dependent weights at the stage where the second spacing problem is formed, the degeneracy costs a constant (the number of classes, $O(1/\varepsilon)$), and h187's conditional yield stands: $\eta^{\ast} = 77/1017 = 0.0757$.

(b) Merge by Cauchy–Schwarz at the Hölder stage (weights already in absolute value, as in the standard form of the method as recalled, confidence $0.6$): the degenerate labels add with multiplicity $D$ inside the $2k$-th moment, costing $D^{1/2k}$ in the final bound; with $2k = 4$ (fourth root): $D^{1/4} = Y^{(2/9 - \eta/3)/4}$.

(c) Pessimistic: $D^{1/2}$.

## 4. Yields (conditional, heuristic transfer of the averaged exponent as in h185 Section 5.4)

Requirement at the block: $K_0X^{s}\,D^{a} \le Y^{1/3}$ with $s = 131/208 = 0.62981$, $K_0 = 1.14XY^{-1/3}$, $D = Y^{2/9 - \eta/3}$, $X = Y^{1/3 + \eta}$. Exponents:
$$\eta\,(1 + s - a/3) + \tfrac{s}{3} + \tfrac{2a}{9} \le \tfrac13 \quad\Longrightarrow\quad \eta^{\ast}(a) = \frac{(1 - s)/3 - 2a/9}{1 + s - a/3}.$$
$a = 0$: $\eta^{\ast} = 0.12340/1.62981 = 0.0757$ ($X \le Y^{0.409}$, $45$ %). $a = 1/4$: $0.06784/1.54648 = 0.0439$ ($X \le Y^{0.377}$, $26$ %; Farey route $1/27 = 0.037$, Bourgain $0.0423$). $a = 1/2$: $0.01228/1.46314 = 0.0084$. (Hand arithmetic; the constants $0.63h^{1/3}$ and $1/\varepsilon$ factors are dropped as in h187.)

## 5. Status

- Translation identity $hf(x) + RY/x^2 = hf(x - R/h) - R^2\gamma_x/h + O(R^3f^{\prime\prime\prime}/h^2)$: **proved** (Taylor; $Y/x^2 = -f^{\prime}$).
- Displacement $x_\nu(h,R) = x_0 + R/h\,(1 - \tfrac32e)$: **proved** to second order; measured (P1 fails at the $1$ % threshold because of the $\tfrac32e$ term, holds at $1.4$ %).
- First-order invariance of the dual data ($g^{\prime\prime}$, $g^{\prime\prime\prime}$ at the displaced point): **proved**; measured $c_1 = 0.0003, 0.0009$; $c_2(g^{\prime\prime}) = -1.502$ against the derived $-3/2$ (P2, P3 hold).
- Second-order change below Huxley's tolerance by $5Y^{-1/6}\varepsilon^{-2}h^{-5/3}$: derived.
- Degeneracy $D = 0.63h^{1/3}(Y/X)^{1/3}$ and the class count: derived (tolerance window of the quadratic coordinate as recalled, confidence $0.7$).
- Where the degeneracy is paid: conditional; outcome (a) needs interval-dependent phase-carrying weights inside the method (the same step h185 Section 3 takes on the first side; not in Huxley's text as recalled); outcome (b) is the standard chain.
- Conditional theorem, updated: *if the method admits the merge (a), Theorem K at every $Y$ for $\eta < 0.0757$; if only (b), for $\eta < 0.0439$, still above the refereed Farey range $1/27$ and above Bourgain's pair.* Both rest on the recalled structure of Huxley's method; nothing here touches the ceiling $Y^{4/9}$ (h185 Section 5) or Theorem N.

Not in scope, noted: the correction term $R^2\gamma_x/h$ exceeds $1$ for $|R| > (h/\gamma)^{1/2} = h^{1/2}Y^{1/4}$ at the top, so the family is a family of exact translates only within "translation clusters" of that size; this affects the dual phases, not the dual data, and is already inside outcome (a)'s phase bookkeeping.
