# Corollary G with all rows: the row tail at almost every prime

Hand-off gapH80, loops 604–607. Closes the gap left in the proof of Corollary G (vertex form) in `LOCATOR_THEOREMS_25DEC.md`, section 6: the rows $s > S$.

## 0. Result

**Theorem (Corollary G, vertex form, all rows; proved modulo the routine assembly of Theorem P and the recalled citations below).** For almost all primes $p$ in the sense of Theorem P, the locator at level $z = 31$ visits
$$(1 + o(1))\,2F_p\,c'\,p^{1/3}\ln(A/z)\,Q(p)$$
hull vertices, where the sum defining $F_p$ runs over **all** surviving rows, not only $s \le S$. The step form (boundary count $B$) stays "derived and computed": the integer-average law for $B$ is not a theorem, and the deterministic bound of Lemma T2 for $B$ is far too weak to replace it.

The proof uses, beyond the manuscript: (i) the exact surviving-row rule of the program (Lemma T1), (ii) a deterministic vertex bound $V(N) \ll N^{7/18}$ from Andrews' theorem (Lemma T2), (iii) the fact that the windows of different runs are disjoint, so the prime-sum of the tail is bounded by an integer-sum (Lemma T3), to which Theorem 5.1 applies, and (iv) Markov with $S = \ln Y$ and a union bound over the $S$ small rows (Lemma T4).

## 1. The surviving rows (Lemma T1; proved, read from the code)

`winpar.c`, `window_parity(p, h)`: with $x = p + h$ and $R = \lfloor x^{1/4}\rfloor$,

- for every squarefree $s \le R$ with $\lfloor x/s^2\rfloor \ne \lfloor p/s^2\rfloor$, i.e. with a multiple of $s^2$ in $(p, x]$, two calls $D_{\rm half}(\lfloor x/s^2\rfloor)$, $D_{\rm half}(\lfloor p/s^2\rfloor)$; rows with equal floors are skipped;
- the rows $s > R$ are located by the pair count $T$ (bisection on $\#\{(s, m) : s^2m \in (p, x]\}$); each located squarefree $s > R$ costs the same two calls, now at $N \le x/R^2 \le 2\sqrt x$.

So the hull cost of a window is $2\sum_{s \in \mathcal S(W)}\mathrm{walk}(\cdot)$ with $\mathcal S(W) = \{s$ squarefree$: s^2 \mid n$ for some $n \in W\}$, exactly Lemma 1.1 of the manuscript. $|\mathcal S(W)| \le \sqrt h + \sum_{n \in W}\#\{s > \sqrt h : s^2 \mid n\} \le \sqrt h + h\max_{n \le 2Y}2^{\omega(n)} \ll_h Y^{o(1)}$: finitely many rows per window, but $s$ unbounded over $p$. The pair-count cost of the $s > R$ rows is not hull-walk cost; it sits in the implementation factor of section 104.

**Measured** (`rows.py`, `winpar nextlog`, 40 starts at $10^9$ and $10^{12}$, 12 at $10^{14}$): share of the run's hull vertices from rows $s > 8$: $1.9$ %, $2.0$ %, $2.6$ %; from rows $s > 100$: $0.05$ %, $0.05$ %, $0.02$ %. The model share $\sum_{s > 8}\min(1, h/s^2)s^{-2/3}/F(h) \approx 3$ % at $h = 6.5$ is an upper estimate (the $s > 8$ hulls sit at smaller $N$, with a smaller $\ln(A/z)$).

## 2. Deterministic hull bounds (Lemma T2)

Let $\mathcal H(N)$ be the lower hull chain of Lemma 1.2 (points $(a, \lfloor N/a\rfloor + 1)$, $z < a \le A$, $z = 2(2N)^{1/3} + 1$, $A = \sqrt N$), $V(N)$ its vertices, $B(N)$ its boundary lattice points.

**(a) Trivial bound (proved).** The chain is strictly monotone in both coordinates, so
$$V(N) \le B(N) \le (A - z) + \Bigl(\frac Nz - \frac NA\Bigr) + 2 \le \sqrt N + \frac{N^{2/3}}{2 \cdot 2^{1/3}} + 2 \ll N^{2/3}.$$
Measured $B/(\sqrt N + N/z + 2) = 0.028, 0.0085, 0.0025, 0.0007, 0.0002$ at $N = 10^8, \dots, 10^{16}$ (`andrews_out.txt`).

**(b) Andrews bound for the vertices (proved modulo the recalled theorem).** The chain together with the chord joining its endpoints is a convex lattice polygon with $V(N) + O(1)$ vertices. Its area is at most the area between the hyperbola $y = N/x$ and the chord over $[z, A]$:
$$\mathrm{Area} \le \frac{(A - z)}2\Bigl(\frac Nz + \frac NA\Bigr) - N\ln\frac Az \le \frac{N^{3/2}}{2z} \le \frac{N^{7/6}}{4 \cdot 2^{1/3}} = 0.198\,N^{7/6}.$$
Andrews' theorem (G. E. Andrews, Trans. Amer. Math. Soc. 106 (1963) 270–279; also V. I. Arnold 1980 and Bárány–Pach, Combin. Probab. Comput. 1 (1992) 295–302; recalled, high confidence): a convex lattice polygon with $v$ vertices has area $\ge c_0v^3$ with an absolute $c_0 > 0$. Hence
$$V(N) \le C_0\,N^{7/18}, \qquad C_0 = (0.198/c_0)^{1/3}.$$
Measured $V^3/\mathrm{Area}_{\rm chord} = 1.79, 1.86, 1.39, 1.06, 0.77$ and $V/N^{7/18} = 0.56, 0.63, 0.61, 0.57, 0.52$ at $N = 10^8, \dots, 10^{16}$: the ratio is bounded, as the theorem requires, and decreasing, as the true order $N^{1/3}\ln N < N^{7/18}$ requires. The exponent $7/18$ is what the tail needs; the parent's attempt at a deterministic $N^{1/3}$ polylog bound is not needed and is left open (a convex-geometry worst case gives $N^{5/12}$ for $B$, which is why the step form is not covered).

## 3. Prime sum bounded by an integer sum (Lemma T3; proved)

Fix the window $[Y, Y + H]$, $H = Y^\theta$, $\theta \in (7/12, 2/3)$. For a prime $p$ in it let $g_p = p_{\rm next} - p$ and let $\mathcal C_S(p)$ be the number of hull vertices visited by the run at $p$ in rows $s > S$. A run's windows partition $(p, p_{\rm next}]$, and runs of different primes are disjoint. A row $s$ survives a window $W$ iff $s^2m \in W$ for some $m$, and then its two calls are at $m$ and $m - 1$. Hence every pair $(s, m)$ with $s^2m \in (Y, Y + H + g_{\max}]$ is charged to at most one run, and
$$\sum_{p \in [Y, Y + H]\ \rm prime}\mathcal C_S(p) \;\le\; 2\sum_{s > S\ \rm sqfree}\ \sum_{m \in I_s}\bigl(V(m) + V(m - 1)\bigr), \qquad I_s = \Bigl(\frac Y{s^2}, \frac{Y + H + g_{\max}}{s^2}\Bigr],$$
with $g_{\max} \le Y^{0.525} = o(H)$ (Baker–Harman–Pintz; recalled, high). Split the rows:

- **$S < s \le s_1 := Y^{\theta - 1/2}/\ln Y$.** Then $|I_s| \approx H/s^2 \ge \sqrt{Y}/s \cdot \ln Y \gg \sqrt{Y/s^2}$ and $|I_s| = o((Y/s^2)^{2/3})$, so Theorem 5.1 (integer parameters, mean of $V$ over an interval) applies at scale $Y' = Y/s^2$:
$$\sum_{m \in I_s}V(m) = (1 + o(1))\,\frac H{s^2}\,c'\Bigl(\frac Y{s^2}\Bigr)^{1/3}\ln\frac{A'}{z'} \ll \frac{H\,Y^{1/3}\ln Y}{s^{8/3}}.$$
Summing, $\ll H\,Y^{1/3}\ln Y\cdot S^{-5/3}$.
- **$s_1 < s \le R = Y^{1/4}$.** Lemma T2(b): $V(m) \ll (Y/s^2)^{7/18}$ and $|I_s| \le H/s^2 + 1$:
$$\sum_{s > s_1}\Bigl(\frac H{s^2} + 1\Bigr)\Bigl(\frac Y{s^2}\Bigr)^{7/18} \ll H\,Y^{7/18}s_1^{-16/9} + Y^{7/18}R^{2/9} = H\,Y^{7/18 - (16/9)(\theta - 1/2)}(\ln Y)^{16/9} + Y^{4/9}.$$
The first term is $o(HY^{1/3})$ iff $\frac1{18} < \frac{16}9(\theta - \frac12)$, i.e. $\theta > \frac{17}{32} = 0.531$, true for $\theta > 7/12$; the second is $o(HY^{1/3}/\ln Y)$ since $\theta > 1/9$.
- **$s > R$.** $N \le 2\sqrt Y$, so each call costs $\ll Y^{7/36}$ by Lemma T2(b), and a window holds $\ll_h Y^{o(1)}$ such rows (Lemma T1): $o(Y^{1/3})$ per window, deterministic.

Altogether
$$\sum_{p}\mathcal C_S(p) \ll H\,Y^{1/3}\ln Y\cdot S^{-5/3} + o(HY^{1/3}) + \sum_p Q(p)\,o(Y^{1/3}).$$

## 4. Markov and the union bound (Lemma T4; proved)

The window holds $(1 + o(1))H/\ln Y$ primes (Huxley, $\theta > 7/12$). Dividing, the mean of $\mathcal C_S(p)$ over primes is
$$\ll Y^{1/3}(\ln Y)^2S^{-5/3} + o(Y^{1/3}\ln Y)\cdot\overline{Q},$$
against the main term $\mu(p)Q(p) \asymp Y^{1/3}\ln Y\cdot Q(p)$ ($\ln(A/z) \asymp \ln Y$). Take $S = \ln Y$. Then the mean tail is $\ll (\ln Y)^{-2/3}\cdot Y^{1/3}\ln Y = o(\mu)$, and by Markov
$$\#\{p : \mathcal C_S(p) \ge \varepsilon\mu(p)\} \le \frac{\sum_p\mathcal C_S(p)}{\varepsilon\mu} \ll \frac{(\ln Y)^{-2/3}}{\varepsilon}\cdot\frac H{\ln Y} = o\Bigl(\frac H{\ln Y}\Bigr).$$
(The $Q(p)$-weighted $o(Y^{1/3})$ term is handled the same way after restricting to primes with $g_p \le (\ln Y)^2$, which excludes at most $H/(\ln Y)^2 = o(H/\ln Y)$ primes since $\sum_pg_p \le H + g_{\max}$.)

**Rows $s \le S = \ln Y$.** For each such $s$, Theorem P at scale $Y' = Y/s^2$ with the pull-back of the manuscript: the window of $m$-values has length $H/s^2 = (Y')^{\theta'}$ with $\theta' = (\theta\ln Y - 2\ln s)/(\ln Y - 2\ln s) \to \theta > 7/12$; a bad block of $\Delta' = (Y')^{1/4}$ consecutive $m$ pulls back, for each of the $\le h$ residues $a$, to $s^2\Delta' + g$ consecutive integers $p$, and with $g \le (\ln Y)^2 \ll s^2\Delta'$ Brun–Titchmarsh (Montgomery–Vaughan, $2L/\ln L$ with $L \ge Y^{1/4}$) bounds the primes in it by $8.1\,s^2\Delta'/\ln Y$; so the bad primes of row $s$ number $\le 8.1\,h\,\beta_s H/\ln Y$ with $\beta_s \ll \delta^{-2}(Y')^{-1/1512}$. Union over $s \le S$: exceptional fraction $\ll h\,\delta^{-2}\,S\,(Y/S^2)^{-1/1512} = o(1)$. Theorem L$_{\rm hyp}$ at scale $Y'$ makes all $m$ of one run equal to $o(1)$, as for $s = 1$.

**Remark on $s = 1$.** The manuscript's sentence "all arguments lie in one block of Theorem L$_{\rm hyp}$ at $p$" needs $g_p \le \Delta = Y^{1/4}$; the gap-sum argument above gives it for all but $O(H/Y^{1/4})$ primes. Add this clause.

Combining: outside an exceptional set of primes of relative size $o(1)$, every row $s \le \ln Y$ has all its hulls within $\delta$ of $\mu(p/s^2)$, and the rows $s > \ln Y$ contribute less than $\varepsilon\mu(p)Q(p)$ in total. Since $\sum_{s \le \ln Y}$ of the row weights converges to $F_p$ ($\sum_{s > S}\min(1, h/s^2)s^{-2/3} \ll hS^{-5/3}$), the total is $(1 + O(\delta + \varepsilon))\,2F_pc'p^{1/3}\ln(A/z)Q(p)$. $\blacksquare$

## 5. What is and is not proved

| statement | status |
|---|---|
| Lemma T1 surviving rows | proved (code read; shares measured) |
| Lemma T2(a) trivial bound $\ll N^{2/3}$ | proved; checked |
| Lemma T2(b) $V \ll N^{7/18}$ | proved modulo Andrews 1963 (recalled, high); checked on 5 hulls |
| Lemma T3 prime sum $\le$ integer sum | proved (disjoint runs) |
| Theorem 5.1 at scale $Y/s^2$, $s \le Y^{\theta - 1/2}/\ln Y$ | as in the manuscript (modulo routine assembly) |
| Lemma T4 Markov, $S = \ln Y$, union bound | proved |
| Corollary G vertex form, all rows | proved modulo Theorem P's assembly + Andrews + BHP/Huxley/M–V (all recalled) |
| Corollary G step form | unchanged: derived and computed (no integer-average theorem for $B$; deterministic $B$ bound too weak) |

Replacement text for the manuscript (end of the proof of the vertex form): "For $s \ge 2$ the arguments are hulls at scale $p/s^2$. Rows $s \le \ln Y$: Theorem P at scale $p/s^2$ with the pull-back of blocks and a union bound over the $\ln Y$ rows. Rows $s > \ln Y$: the runs of distinct primes are disjoint, so the prime-sum of their cost is at most the integer-sum $2\sum_{s > \ln Y}\sum_{m \in I_s}(V(m) + V(m-1))$, which Theorem 5.1 (for $s \le Y^{\theta - 1/2}/\ln Y$) and the deterministic bound $V(N) \ll N^{7/18}$ from Andrews' theorem (for larger $s$) make $\ll HY^{1/3}(\ln Y)^{-2/3}$; Markov then bounds the primes where this tail exceeds $\varepsilon\mu$ by $o(H/\ln Y)$. Gaps $g_p \le (\ln Y)^2$ for all but $o(H/\ln Y)$ primes keep every run inside one block. See `../gap/h80/PROOF.md`."

Files: `PROOF.md`, `rows.py`, `rows_out.json`, `andrews_out.txt`, `winpar.c` (copy of h67, unchanged).
