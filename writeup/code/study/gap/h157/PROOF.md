# gapH157 (loops 995-1000): a pointwise power saving for the coherent part $R$: what the exponential-sum route proves at every $Y$, and where it stops

Setting (sections 168-169, 179/186, 188): band $z = Y^{0.41} < x \le \sqrt Y$, slope range $S = Y^{0.18}$, $T = Y^{1/6}$, $\ell = 0.09\ln Y$; directions $v = (q, p')$ primitive with $q \le p' < Sq$, $n = qp' \le n_{\max} = (20\sqrt Y)^{2/3} = 7.4\,Y^{1/3}$ ($\lambda \le 40$); $\lambda_v = 2n^{3/2}/\sqrt{Y+1}$, depth phase $\varphi_n = \{-2\sqrt{n(Y+1)}\}$, shift $s_v = (p'^{-1} \bmod q)/q$; $R(Y) = \sum_v g_v(\varphi_{n_v})$ with $g_v = g(\lambda_v, s_v, n_v; \varphi)$ from the comb-model profiles (`common.py` of h144). Trivial pointwise bound $\sum_v\sup|g_v| = 0.37\,T^2\ell = 0.53$-$0.55\,\mu$ at $10^8$-$10^{12}$ (`ranges_*.log`, `qshare.log`). Files: `ranges.py` (+ `ranges_1e8/1e10/1e12.log`, `ranges_*.json`), `shiftshare.py` (+ `shiftshare_1e8/1e10.log`, json), `qshare.py` (+ `qshare.log`, `qshare.json`), `common.py` (copy).

## 1. The weights are smooth where the weight is (computed; the brief's premise corrected)

The profile $g_v$ depends on the direction through $(\lambda_v, n_v)$, smooth, and through the shift $s_v = \overline{p'}/q$, arithmetic. Splitting $g = \bar g + (g - \bar g)$ with $\bar g(\lambda, n; \varphi)$ the average of $g$ over $s$ uniform on $[0, 1)$ ($24$ values; `shiftshare.py`, $25$ directions per $\lambda$-bin, $10^8$ and $10^{10}$):

| $\lambda$ | share of trivial bound ($10^{10}$) | $\sum\sup|g - \bar g| / \sum\sup|g|$ ($10^8$, $10^{10}$) | $L^2$ share of $g - \bar g$ |
|---|---|---|---|
| $[0, 0.1)$ | $0.371$ | $0.000$, $0.001$ | $0.000$ |
| $[0.1, 0.5)$ | $0.284$ | $0.036$, $0.034$ | $0.000$ |
| $[0.5, 1)$ | $0.129$ | $0.120$, $0.102$ | $0.003$, $0.002$ |
| $[1, 2)$ | $0.127$ | $0.249$, $0.288$ | $0.018$, $0.024$ |
| $[2, 4)$ | $0.076$ | $0.263$, $0.277$ | $0.031$, $0.034$ |
| $[4, 8)$ | $0.013$ | $0.551$, $0.500$ | $0.32$, $0.24$ |

Weighted by the trivial shares, the shift-dependent (arithmetic) part is $0.08$-$0.09$ of the trivial bound, i.e. $0.045\,\mu$, at both scales; in variance it is below $1$ % (the variance sits at $\lambda < 0.5$, where the profiles do not see the shift at all: there the first lattice line already carries $W_0 = \sqrt{8\varphi/\lambda} \gg 1$ comb points and the comb's offset is irrelevant). So, contrary to the framing of section 188 ("the weights are arithmetic"), $R = R^{\rm sm} + R^{\rm ar}$ with
$$R^{\rm sm}(Y) = \sum_j\sum_{(q, p')}\hat{\bar g}_j(\lambda_{qp'}, qp')\,e\bigl(2j\sqrt{qp'(Y+1)}\bigr),\qquad |R^{\rm ar}(Y)| \le 0.09\sum_v\sup|g_v| \approx 0.045\,\mu,$$
a smooth bilinear sum over the primitive pairs $(q, p')$ in the band plus a remainder of less than one twentieth of the main term. (The coprimality $(q, p') = 1$ is removed by Möbius, $\sum_{d \mid q, d \mid p'}\mu(d)$, which multiplies the phase by $d$ and shortens both ranges by $d$; it changes no exponent below and is suppressed.)

## 2. The type-I bound and its range (derived; exponent pair $(1/6, 2/3)$ recalled)

For fixed $(j, q)$ the inner sum runs over $p'$ in an interval of length $P = \min(Sq, n_{\max}/q)$ with phase $f(p') = 2j\sqrt{qp'(Y+1)}$, $F := Pf'(P) \asymp j\sqrt{qPY}$, and smooth weight $\hat{\bar g}_j(\lambda(qp'), qp')$ of bounded variation in $p'$ (the comb-model profiles are $\theta$-averages of indicators of conditions smooth in $\lambda$; derived, not checked here). Partial summation and the exponent pair $(k, l) = (1/6, 2/3)$ give $\sum_{p'} \ll (F/P)^{1/6}P^{2/3}$, a saving over the trivial $P$ of
$$\sigma(q) = (F/P)^{1/6}P^{-1/3},\qquad\text{non-trivial iff } F < P^3 .$$
Three regimes (with $S = Y^{0.18}$, $n_{\max} = 7.4\,Y^{1/3}$, $j = 1$):
- $q < Y^{0.025}$ ($P = Sq$, $F > P^3$): no saving. These directions are a vanishing share of the trivial bound ($Y^{0.23}$ of the $Y^{1/3}$ directions; measured share $0.18, 0.09, 0.05$ at $10^8, 10^{10}, 10^{12}$ for $q = 1$).
- $Y^{0.025} < q < Y^{0.077}$ ($P = Sq$): $\sigma = Y^{1/120}q^{-1/3}$, from $1$ down to $Y^{-0.017}$.
- $Y^{0.077} < q < Y^{1/9}$ ($P = n_{\max}/q$): $\sigma = c\,q^{1/2}Y^{-1/18}$, from $Y^{-0.017}$ back up to $1$ at $q = Y^{1/9}$ ($F = P^3$ there: $j\sqrt{qY\cdot n_{\max}/q} = (n_{\max}/q)^3 \iff q^3 \asymp Y^{1/3}$).
- $q > Y^{1/9}$: no saving from any exponent pair ($F > P^3$). The second-derivative parameter of the inner sum is $\lambda_2 = q^2/\lambda_v \ge 1/40$ everywhere, and in fact no direction in range has $\lambda_2 < 4$ (`ranges_*.log`), so the plain van der Corput lemma gains nothing anywhere; the gains above come from the $A$-process ($(1/6, 2/3) = A(1/2, 1/2)$).

The $j$-sum converges with the saving: $\sum_j|\hat{\bar g}_j|\,j^{1/6} < \infty$ since the class coefficients decay like $j^{-1.37}$ (section 188) and the single profiles like $j^{-1.5}$.

**The complementary range is not reachable by the bilinear tools either (derived).** For $q \in (Y^{1/9}, \sqrt{7.4}\,T)$ and $p' \in (q, n_{\max}/q)$: (a) swapping the roles ($q$ as inner variable) is worse, $q \le p'$; (b) Cauchy-Schwarz in $q$ leaves $\sum_q e(2j\sqrt{Yq}(\sqrt{p'} - \sqrt{p''}))$ with $F_q \asymp j\sqrt{YQ}\,|p' - p''|/\sqrt P$, non-trivial only for $|p' - p''| < \sqrt{7.4}\,Q^2Y^{-1/3}/j < 1$ when $Q < Y^{1/6}$: no off-diagonal gain; (c) Cauchy-Schwarz in $p'$ leaves $\sum_{p'}e(2j\sqrt{Yp'}(\sqrt{q_1} - \sqrt{q_2}))$, non-trivial only for $|q_1 - q_2| < 7.4^{5/2}Y^{1/3}/(jQ^2)$, which covers all pairs only for $Q < 2.6\,Y^{1/9}$: the same threshold; (d) the $B$-process (Poisson) on the $p'$-sum produces a dual sum of length $F/P \asymp jqY^{1/3}$, longer than $P = n_{\max}/q$ as soon as $q > 3$. So in the range $q > Y^{1/9}$ the terms $e(2\sqrt{Yqp'})$ have $F$ larger than the cube of every available summation length, in both variables and after every standard transformation.

**Share of the obstructed range (computed, `qshare.py`, $\lambda < 8$ common cutoff).** Share of the trivial bound with $q > Y^{1/9}$: $0.235, 0.293, 0.313$ at $10^8, 10^{10}, 10^{12}$ (rising slowly; the direction count is logarithmic in $q$ up to $\asymp T$, so the limit is a positive constant); with $q > Y^{1/18}$: $0.70, 0.76, 0.83$. The obstructed part is therefore about $0.3 \times 0.53\,\mu = 0.17\,\mu$ at $10^{12}$ and tends to a positive fraction of $\mu$.

## 3. The arithmetic part (derived)

$R^{\rm ar}$ lives at $\lambda \ge 0.5$ and depends on $p'$ only through $\overline{p'} \bmod q$. For fixed $q$, split $p'$ into its $q$ residue classes: within a class the shift is constant and the weight is smooth in $p'$, so each class is a type-I sum of length $P/q$ with the same phase; non-trivial iff $F < (P/q)^3$, i.e. (with $P = n_{\max}/q$) $q < 2.25\,Y^{1/18}j^{-1/6}$. So $R^{\rm ar}_{q < Y^{1/18 - \varepsilon}} \ll Y^{1/3 - \delta}$ for every $Y$, and $R^{\rm ar}_{q \ge Y^{1/18}}$ (trivially at most $0.045\,\mu$, in fact less since most of the arithmetic weight sits at $\lambda \in [1, 8)$ with $q$ spread over the whole range) is the Kloosterman-type remainder: a sum over $q$ of sums over residue classes of $\overline{p'} \bmod q$, where the phase is the same for all classes and only the weights differ by the class; no cancellation between classes is available without an estimate for $\sum_{p' \equiv r (q)}e(2j\sqrt{Yqp'})$ of length below $Y^{1/3}/q^2$, which is the obstruction of section 2 again.

## 4. Statement (Theorem R, partial) and conclusion

**Theorem R$'$ (proved modulo: the response-law model of sections 168-169 for $R$ (derived), the exponent pair $(1/6, 2/3)$ (theorem), and bounded variation in $p'$ of the $s$-averaged profiles (derived from the comb model)).** For every integer $Y$ and every $\varepsilon > 0$,
$$R^{\rm sm}_{q \le Y^{1/9 - \varepsilon}}(Y) + R^{\rm ar}_{q \le Y^{1/18 - \varepsilon}}(Y) \ \ll_\varepsilon\ Y^{1/3 - \delta(\varepsilon)}\ell,\qquad \delta(\varepsilon) = \min(\varepsilon/2, 0.017) ,$$
where the subscript restricts the sum over directions to $q$ in the stated range. In words: the part of the coherent fluctuation carried by directions with small first coordinate $q$ is $o(\mu)$ at every $Y$, by exponent pairs alone.

**What is not proved, and why (derived, computed).** The directions with $q > Y^{1/9}$ carry a share of the trivial bound tending to a positive constant ($0.31$ at $10^{12}$, about $0.17\,\mu$), and for them every exponential-sum transformation (type I in either variable, type II via Cauchy-Schwarz in either variable, the $B$-process) leaves a sum whose frequency parameter exceeds the cube of its length: no cancellation at a single $Y$ is provable by these tools. The arithmetic remainder beyond $q = Y^{1/18}$ is at most $0.045\,\mu$ and open in the same way. Hence the every-$Y$ statement reachable by this route is
$$V(Y) = \mu(Y)\,(1 + O(0.2)) + Q(Y) + o(\mu)\quad\text{for every } Y\ \text{(modulo the model)},$$
a bounded-ratio law, not the exact constant; the exact constant at every $Y$ needs cancellation among the $\asymp Y^{1/3}$ terms with $q \in (Y^{1/9}, \sqrt{7.4}\,T)$, $p' \in (q, 7.4\,Y^{1/3}/q)$, i.e. the terms $e(2\sqrt{Yqp'})$ with both $q, p'$ of size between $Y^{1/9}$ and $Y^{2/9}$.

**The route that covers all $q$ (recalled, conditional).** Theorem H (section 159, refereed 162) does not split by $q$: it treats $\sum_n w(n)\hat{\bar g}_j(\lambda_n)e(2j\sqrt{n(Y+1)})$ as a divisor-type sum via the Möbius and sector identities and bounds it by $Y^{\theta + \varepsilon}$ at every $Y$ modulo R1 (the divisor exponent) and R2 (an exponent pair); section 1 shows that this smooth half is $0.91$ of $R$ in the trivial norm and $0.99$ in variance, so modulo R1 and R2 the open part of $R$ is only the arithmetic remainder beyond $q = Y^{1/18}$, at most $0.045\,\mu$.

**Correction to section 188.** "The weights are arithmetic, so the exponent-pair bound applies only through Theorem H's route" overstates: $91$ % of the trivial bound and $99$ % of the variance of $R$ have smooth weights; what blocks the direct exponent-pair bound is not the weights but the range $q > Y^{1/9}$, where the phase is too fast for the lengths available. The unconditional every-$Y$ result is Theorem R$'$ above; the conditional one (modulo R1, R2) is $R = o(\mu) + O(0.045\,\mu)$.

Labels: section 1 computed (two scales, $150$ directions each); section 2 derived with the recalled pair, shares computed; section 3 derived; Theorem R$'$ proved modulo the three named inputs; the obstruction statement derived; the Theorem H consequence recalled and conditional.
