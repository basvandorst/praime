# gapH100: the every-prime hull statement is a sixth-moment statement; no continuity lemma is needed at integer $Y$; the moment is SC$^{\ast\ast}$ at order six

Files: `PROOF.md` (this), `PREDICTION.txt` (sha `bccc4e93…`, registered 19:06:02 UTC before any run), `REGISTERED.sha256`, `tails.py`, `tails_1e8.json`, `tails_1e9.json`, `tails_1e10.json`, `run_1e10.log`.

Notation as in the vertex and locator manuscripts: $V(Y)$ the vertex count of the upper integer hull of $\{(a, \lfloor Y/a\rfloor + 1)\}$ over the band $z < a \le A = \sqrt Y$; $T = Y^{1/6}$; $\mu(Y) = c'\,Y^{1/3}\ln(A/z)$ the mean law (Theorem 4/5 of the vertex manuscript, proved); a window $W = W(Y_0, H) = [Y_0, Y_0 + \sqrt{Y_0}\,H] \cap \mathbb Z$; $\mathbb E_W$ the uniform average over $W$; $\sigma^2 T^2$ the window variance (section 99: $\sigma^2 = 0.33$–$0.40$ empirically, $H$-independent; proved only $\mathrm{Var} \ll \mu^2 Y^{-1/756}$, Theorem P).

## 1. What "every prime" needs, counted exactly

The locator cost at a prime $p$ is $V(p)$ and $V(p + h)$ up to the step factor, so the every-prime cost statement is: for every $\delta > 0$ there is $Y_1(\delta)$ with $|V(Y) - \mu(Y)| \le \delta\mu(Y)$ for every integer $Y \ge Y_1$. Integers, not reals: the hyperbola hull is only ever evaluated at integer $Y$.

**Lemma 1** *(proved, Markov)*. For $k \ge 1$ and a window $W$,
$$\#\{Y \in W : |V(Y) - \mathbb E_W V| > \tfrac{\delta}{2}\mu\} \le |W|\,\frac{M_{2k}(W)}{(\delta\mu/2)^{2k}}, \qquad M_{2k}(W) = \mathbb E_W (V - \mathbb E_W V)^{2k}.$$
With the mean law $\mathbb E_W V = \mu(1 + o(1))$ (Theorem 4/5; the window mean is the theorem's average once $H \ge 1$, see the manuscript's Theorem 5 with $H$ fixed), the deviation from $\mathbb E_W V$ and from $\mu$ differ by $o(\mu)$, absorbed in $\delta/2$.

**Counting** *(proved)*. A dyadic block $[Y_0, 2Y_0]$ has $Y_0 = T^6$ integers. If $M_{2k}(W) \le K_{2k}\,T^{2k}$ for every window in the block (the Gaussian form, since $\mathrm{Var} \asymp T^2$), the number of exceptional integers in the block is at most
$$T^6\cdot\frac{K_{2k}T^{2k}}{(\delta c'/2)^{2k}T^{4k}\ln^{2k}(A/z)} = \frac{K_{2k}}{(\delta c'/2)^{2k}}\;T^{6 - 2k}\ln^{-2k}(A/z).$$
- $k = 1$ (variance, even with the true $\sigma^2T^2$): $T^4$ exceptions per block, density $T^{-2} = Y^{-1/3}$. Theorem P's proved variance gives only density $Y^{-1/1512}$; the true variance would give $Y^{-1/3}$, still almost-all.
- $k = 2$ (fourth moment): $T^2\ln^{-4}$ exceptions per block: at most $Y^{1/3}$ exceptional integers below $2Y$, i.e. **at most $Y^{1/3}$ exceptional primes**, each with cost at most the deterministic $B \ll Y^{4/9}$ (Lemma B4): a locator with the cost law at every prime but $Y^{1/3}$ of them.
- $k = 3$ (sixth moment): $\ln^{-6}(A/z)$ exceptions per block, summable over dyadic blocks ($\ln(A/z) = 0.09\ln Y$ grows): **finitely many exceptional integers in all.**

**Theorem E** *(proved, conditional on K$_6$)*. Suppose there are $H \ge 1$ and $K_6$ such that for every window $W(Y_0, H)$ with $Y_0$ large,
$$\text{(K}_6)\qquad \mathbb E_W(V - \mathbb E_W V)^6 \le K_6\,T^6\,\ln^{5 - \varepsilon}(A/z)$$
for some $\varepsilon > 0$. Then for every $\delta > 0$, $|V(Y) - \mu(Y)| \le \delta\mu(Y)$ for all but finitely many integers $Y$. *Proof*: the count above with $k = 3$ gives at most $K_6(2/(\delta c'))^6\ln^{-1-\varepsilon}(A/z)$ exceptions in $[Y_0, 2Y_0]$; summed over $Y_0 = 2^j$ this is $\ll \sum_j j^{-1-\varepsilon} < \infty$, so the exceptional set is finite. Effective $Y_1(\delta)$ follows from effective $K_6$ and an effective mean law. $\square$

Three remarks on the shape of the requirement, all proved by the display above.
1. **No continuity lemma.** The real-$r$ programme (section 86's conditional theorem) needed Theorem L to pass from a window average to every $r$, at a loss of $T^2$ sample points per unit $r$. At integer $Y$ the union bound is over the integers themselves, and the deviation is $\delta\mu/\mathrm{sd} \asymp \delta T\ln(A/z)$ standard deviations, so three Gaussian orders ($T^{-6}$) already beat the $T^6$ integers of a dyadic block. Theorem L for the hyperbola (section 89, sketch) is not on the every-prime path.
2. **Slack.** The truth (Gaussian, section 75/99 and the registered test below) is $M_6 \approx 15\sigma^6T^6 \approx 0.5\,T^6$; K$_6$ asks for $T^6\ln^{5-\varepsilon}$: a factor $\ln^5$ of room. For the fourth moment the room is $\ln^3$ but the conclusion is weaker (remark on $k = 2$). For $k \ge 4$ the requirement $M_{2k} \ll T^{4k - 6}$ is a saving of exactly $T^6 = Y$ over the trivial bound $\mu^{2k}$ at every order, and it is this fixed saving, not Gaussianity to all orders, that "every prime" means. Sub-Gaussian or large-deviation statements (Hypothesis K of the brief, exponential moments) are not needed: they would be needed only if the deviation were $o(T)$ standard deviations, and it is $\asymp T\ln$.
3. **What K$_6$ costs in the Fourier picture.** By the cluster large sieve (section 86) the window second moment is the cell sum $\sum_c|A_c|^2$; the sixth moment is the sum over six-tuples of frequencies with $\xi_1 + \xi_2 + \xi_3 - \xi_4 - \xi_5 - \xi_6 = O(1/H)$ weighted by $e(R(\xi_1 + \cdots - \xi_6))$. For the pure-norm component, with the integer twist of section 94 ($S(\theta) = \sum a'(n)e(2k_1R\sqrt n + \theta n)$), the sixth moment over $(R, \theta) \in [R, R + H] \times [0, 1]$ is the count of six-tuples with $n_1 + n_2 + n_3 = n_4 + n_5 + n_6$ exactly and $|\sqrt{n_1} + \sqrt{n_2} + \sqrt{n_3} - \sqrt{n_4} - \sqrt{n_5} - \sqrt{n_6}| \lesssim 1/H$, with the phases $e(2k_1R(\cdots))$. The points $(\sqrt n, n)$ lie on a parabola with spacing $1/\sqrt N$ in the first coordinate, so this is a discrete restriction / decoupling sixth moment (Bourgain–Demeter, recalled) **but on a domain of size $H \times N$ in place of the uncertainty box $N \times N$** ($N \sim Y^{1/3} = T^2$, $H = o(T)$): the $R$-average is shorter than the uncertainty scale by $N/H \ge T$, and decoupling gives nothing below that scale. Equivalently the sixth moment at a single $R$ is $\sum_{n_1 + n_2 + n_3 = n_4 + n_5 + n_6}a\cdots a\,e(2k_1R(\sqrt{n_1} + \cdots - \sqrt{n_6}))$, where only the $R$-phases can cancel: the same obstruction as SC$^{\ast\ast}$ (section 100, order two) and $M_R^{\rm hyp}$ (section 97(c)). **K$_6$ is SC$^{\ast\ast}$ at order six; the trivial additive-energy count (Robert–Sargos type $E(N; \delta) \ll N^{2 + \varepsilon} + \delta N^4$ at order four, recalled) needs $H \ge N^2$ and is useless at $H = o(T)$.** No new tool; the gain of this note is the exact size of the target: one fixed moment, factor $\ln^5$ slack, no continuity.

Labels: Lemma 1 and the counting: proved. Theorem E: proved conditional on K$_6$. Remark 3: derived (structure), with the decoupling statement recalled (medium confidence on its exact form; the domain-size objection does not depend on the form).

## 2. Registered test of the Gaussian window law at the needed orders

Registered before the runs (`PREDICTION.txt`, sha `bccc4e93a1b9…`, 19:06:02 UTC): 2000 integer $Y$ uniform in $W(Y_0, 100)$ for $Y_0 = 10^8, 10^9, 10^{10}$; K1 kurtosis in $[2.7, 3.3]$, K2 $\max|V - \bar V|/\mathrm{sd} \le 4.5$, K3 log moment generating function $|L(1) - 1/2| \le 0.08$ and $|L(2) - 2| \le 0.35$, K4 (data check) $\mathrm{Var}/T^2 \in [0.30, 0.45]$.

| $Y_0$ | $T$ | mean | sd | $\mathrm{Var}/T^2$ | skew | kurtosis | $\max\lvert u\rvert$ | $L(1)$ | $L(2)$ | $L(-1)$ | $L(-2)$ | $P(\lvert u\rvert > 2)$ | K1 K2 K3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^8$ | 21.5 | 538.0 | 11.06 | 0.263 | $-0.04$ | 3.10 | 4.07 | 0.492 | 1.882 | 0.516 | 2.210 | 0.048 | pass pass pass |
| $10^9$ | 31.6 | 1295.7 | 18.23 | 0.332 | 0.09 | 2.89 | 3.75 | 0.510 | 2.052 | 0.481 | 1.833 | 0.042 | pass pass pass |
| $10^{10}$ | 46.4 | 3095.6 | 29.69 | 0.409 | 0.01 | 2.89 | 3.42 | 0.499 | 2.004 | 0.493 | 1.886 | 0.042 | pass pass pass |

Sixth-moment ratio $M_6/\mathrm{sd}^6$ (Gaussian 15; sampling sd about 3 at $n = 2000$): $16.3$, $13.8$, $13.9$. Fourth-moment ratio: $3.10$, $2.89$, $2.89$.

Gaussian reference: kurtosis $3 \pm 0.11$ (sd for $n = 2000$), expected maximum of 2000 normals $3.5 \pm 0.3$, $L(1) = 0.5$, $L(2) = 2$, $P(|u| > 2) = 0.046$. The sixth-moment ratio $M_6/\mathrm{sd}^6$ is 15 for a Gaussian; the empirical values are in the json files. K4 at $10^8$ is $0.263$, below the registered band (finite size; at $10^9$ it matches section 99's $0.34$); K4 was declared a data check, not a clause of K.

**Verdict (registered 9/9: K1–K3 at all three scales).** The window distribution of $V$ at integer $Y$ is Gaussian to the sixth moment at $Y = 10^8$–$10^{10}$ with no drift in $T$; the sixth-moment ratio sits at the Gaussian value within sampling error, so K$_6$ holds at this size with its constant $K_6 \approx 15\sigma^6 \approx 0.5$–$1$ against the allowed $\ln^{5 - \varepsilon}(A/z) \approx 5$–$10$ here. The run (19:06–19:09 UTC) supports Theorem E's hypothesis; it proves nothing about K$_6$, which remains SC$^{\ast\ast}$ at order six.

## 3. Status

| item | label |
|---|---|
| Lemma 1, exception count per block $T^{6 - 2k}\ln^{-2k}$ | proved |
| Theorem E: K$_6$ implies the every-integer-$Y$ (hence every-prime) law, finite exceptional set | proved, conditional on K$_6$ |
| $k = 2$ corollary: fourth moment gives at most $Y^{1/3}$ exceptional primes per dyadic block | proved, conditional on K$_4$ |
| no continuity lemma needed at integer $Y$ | proved |
| K$_6$ = sixth-order SC$^{\ast\ast}$; decoupling blocked by the domain size $H \times N$ against $N \times N$ | derived; decoupling form recalled |
| Gaussian law to order six at $10^8$–$10^{10}$ | registered 9/9, computed |
| K$_6$ itself | open |


*Correction (main session, 22:50 UTC; consistency pass h113):* line 5 should read $\mathrm{Var} \ll \mu^2Y^{-1/1512}$ (Theorem P's exceptional fraction $\ll \delta^{-2}Y_0^{-1/1512}$); the $1/756$ has no source. Theorem E is to be read with $H = H(Y_0) \to \infty$, $H = o(T)$ (referee h102).
