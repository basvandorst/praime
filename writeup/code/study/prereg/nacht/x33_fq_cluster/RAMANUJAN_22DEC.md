# The Fano law and the two-variable Ramanujan expansion of $S_4$ (22 December 2026)

Question (after [SECOND_22DEC.md](SECOND_22DEC.md)): $\varphi_0$ is the balance between the measured pair-count variance $\sum_g E(g)^2$ and the Hardy–Littlewood secondary-term prediction. Two tasks: (A) a closed form for the measured side $\sum E^2/Z \approx 0.0195 \ln N$; (B) the HL side in closed form through the Ramanujan expansion of $S_4(\{0, g, g_2, g+g_2\})$ in both variables. Code: [`fano_fit.py`](fano_fit.py), [`ramanujan_check.py`](ramanujan_check.py), [`gauss_fano.py`](gauss_fano.py); inputs the `s2_*`, `f4_*` tables.

## A. The measured side (computed)

All points (Poisson units $\sum E^2/Z$, $Z = \sum_{g \ne 0} bS(g)$):

| $(q,n)$ | (3,5) | (3,7) | (3,9) | (3,11) | (3,13) | (5,5) | (5,6) | (5,7) | (5,9) | (7,5) |
|---|---|---|---|---|---|---|---|---|---|---|
| $\ln N$ | 5.49 | 7.69 | 9.89 | 12.08 | 14.28 | 8.05 | 9.66 | 11.27 | 14.49 | 9.73 |
| $\sum E^2/Z$ | 0.0373 | 0.1478 | 0.1963 | 0.2390 | 0.2760 | 0.1373 | 0.2648 | 0.2321 | 0.2761 | 0.2318 |

Fits (odd $n$, $n \ne q$, $\ln N \ge 7.7$: six points at $q = 3, 5$): $c \ln N$ with $c = 0.0196$, max error 4.9 %; $a + c\ln N$ with $a = 0.010$, $c = 0.0188$, 4.6 %; $a + c \ln\ln N$ with $a = -0.272$, $c = 0.206$, 2.5 %; $A - B/\ln N$ with $A = 0.42$, 4.2 %. On $q = 3$ alone ($n = 7..13$) the one-parameter law is good to 1.7 %, but the local slope per $\ln N$ falls monotonically: $0.0221, 0.0194, 0.0169$ (and $0.0295 \to 0.0137$ at $q = 5$). So **$c$ is not a constant**; $0.0195 \ln N$ is a 2–5 % description over one decade of $\ln N$, and two-parameter forms with a falling slope fit as well. No closed form can be read off: $1/51$, $1/(16\pi) = 0.0199$, $3/(16\pi^2) = 0.0190$ all sit inside the band, which is meaningless. What is settled: the law is $q$-independent in $\ln N$ to 5 % (the $(3,13)$ and $(5,9)$ points coincide at $0.276$), so FOURIER's two Fano factors $0.022\,n$ ($q = 3$) and $0.035\,n$ ($q = 5$) are one law, $c \ln q$ per degree ($0.0214$, $0.0314$). Even $n$ and $n = q$ points are off (character term, [CHARTERM_22DEC.md](CHARTERM_22DEC.md)).

## B. The HL side: structure theorem (proved, checked), size (computed), closed form (open)

**Local coefficients (proved; checked to $4 \cdot 10^{-16}$ at the six primes of degree $\le 2$ over $\mathbb{F}_3$).** With $\nu_P(a,b) = \#\{0, a, b, a+b \bmod P\} = 4 - 2[a{=}0] - 2[b{=}0] - [a{=}b] - [a{=}{-b}] + 3[a{=}b{=}0]$ ($q$ odd), the local factor $f_P(a,b) = (1 - \nu_P/|P|)(1 - 1/|P|)^{-4}$ has the two-variable Fourier expansion $f_P(a,b) = \sum_{\alpha,\beta \bmod P} \hat A_P(\alpha,\beta)\, e((\alpha a + \beta b)/P)$ with
$$\hat A_P(0,0) = 1 + \frac{1}{(|P|-1)^3}, \qquad \hat A_P(\alpha,\beta) = \frac{2[\beta{=}0] + 2[\alpha{=}0] + [\alpha{=}{-\beta}] + [\alpha{=}\beta] - 3/|P|}{|P|^2 (1 - 1/|P|)^4} \quad ((\alpha,\beta) \ne (0,0)).$$
The coefficient lives on four lines through the origin (weights $2, 2, 1, 1$ in units of $|P|^{-2}$) and is $-3|P|^{-3}$ off them. The $\beta = 0$ line reproduces the Ramanujan coefficient of $S_2(g)^2$: that is FOURIER's lemma (zero variance at leading order) as the special case $\beta = 0$.

**Box-sum rule (proved).** For $V = \{\deg < n\}$ and $\beta$ reduced mod $m$ ($\deg m = d$): $\sum_{g \in V} e(\beta g/m) = N\,[\deg \beta < d - n]$. Hence, with the truncated product $S_4^{(D)} = \prod_{\deg P \le D} f_P$ and $P_D = \prod_{\deg P \le D} P$,
$$\sum_{g_2 \in V} S_4^{(D)}(g, g_2) - N\,S_2^{(D)}(g)^2 = N \sum_{m \mid P_D,\ \deg m > n} \prod_{P \nmid m} \hat A_P(0,0) \sum_{\substack{\beta \ne 0 \\ \deg \beta < \deg m - n}} \prod_{P \mid m} T_P(\beta \bmod P,\ y_P), \qquad T_P(b, y) = \sum_{\substack{a \bmod P \\ (a,b) \ne (0,0)}} \hat A_P(a,b)\, e(ay/P),$$
$y_P = g\,(m/P)^{-1} \bmod P$. **Checked** by direct enumeration at $q = 3$, $n = 5$, $D = 2$ (64 moduli, eight shifts $g$): both sides agree to $2 \cdot 10^{-13}$ (`ramanujan_check.py`). Consequence: **every HL secondary term of the pair-count variance comes from moduli of degree $> n$** (characters trivial on the box) **together with the three degenerate columns** $g_2 \in \{0, \pm g\}$, which `fqr.c` excludes from HL4 and which are infinite as untruncated products.

**Size (computed estimate).** For prime moduli $m$ of degree $d > n$ the line sums give $4(q-1)q^{-n}/d$ per degree; summed over $d > n$ and converted to Poisson units ($\times I^2/N^3$) this is $4\sum_{d>n} 1/(n^2 d)$: a harmonic divergence with prefactor $n^{-2}$, i.e. negligible. For composite squarefree $m$ the $\alpha = 0$ line gives $\sum_{\deg m = d} \mu^2(m)\,2^{\omega(m)}\varphi(m)/|m|^2 \sim d\,q^{-d}$ (double pole of $\zeta_A(s)^2/\zeta_A(2s)$), so the tail grows like $\sum_d d \sim D^2$, exactly matching the degenerate columns $\prod_{\deg P \le D}(1 + 2/|P|) \sim D^2$ (and $\prod(1 + 3/|P|)$ for $g_2 = \pm g$). The HL secondary term is therefore the **finite part of a double-pole cancellation** between the composite-moduli tail and the degenerate columns: the function-field analogue of Montgomery–Soundararajan's constant $-h(\gamma + \log 2\pi)$ in $\mathrm{Var}\,\psi(x+h) - \psi(x) = h\log(x/h) - h(\gamma + \log 2\pi)$. Its closed form needs the five-variable divisor expansion of $S_4$ (moduli $m_a \mid g$, $m_b \mid g_2$, $m_- \mid g - g_2$, $m_+ \mid g + g_2$, $m_{ab} \mid \gcd$) with the exact lattice count in $V^2$, which fails to be $N^2/\text{index}$ when $\deg(m_a m_{ab} m_- m_+) > n$; that count is a small-value problem for a linear map and was **not derived** tonight. The targets a closed form must reproduce (fqr's exact HL4, Poisson units): $\mathrm{HL4} - \sum_{g\ne0} b^2 S^2 = -0.018, -0.135, -0.206$ at $(3,7), (3,9), (3,11)$ and $+0.008, -0.110, -0.160$ at $(5,5), (5,6), (5,7)$; the HL side as a whole, $\sum E^2/Z + \varphi_0 = 0.170, 0.225, 0.264$ at $q = 3$, has local slope $0.025 \to 0.018$ per $\ln N$, falling like the measured side. "$b_{HL} - b_{\rm meas} = \varphi_0$" is true by definition and empty until $b_{HL}$ is a formula.

## C. A candidate closed form tested: the Gaussian spectrum (computed; not a law)

If $F(\psi) = F_{\rm lead} + F_{\rm fl}$ with $|F_{\rm lead}|^2 = bN\,\mathrm{tail}_2\,\mu^2(m)/\varphi(m)^2$ and $F_{\rm fl}$ circular Gaussian with $\langle |F_{\rm fl}|^2\rangle = P_0 - P_{\rm lead}$, then $\sum_a \langle (P - P_0)^2 \rangle = \sum_a P_0^2 - \Phi(m) P_{\rm lead}^2$ exactly, so $\mathrm{Fano}_G = \frac{1}{NZ}\sum_{\psi \ne 0}[P_0^2 - \Phi P_{\rm lead}^2]$ from the tables alone:

| $(q,n)$ | $\sum E^2/Z$ | $\mathrm{Fano}_G$ | HL side $\sum E^2/Z + \varphi_0$ | $\mathrm{Fano}_G - \sum E^2/Z$ |
|---|---|---|---|---|
| (3,7) | 0.148 | 0.129 | 0.170 | $-0.019$ |
| (3,9) | 0.196 | 0.203 | 0.225 | $+0.007$ |
| (3,11) | 0.239 | 0.261 | 0.264 | $+0.022$ |
| (5,7) | 0.232 | 0.231 | 0.241 | $-0.001$ |

Class by class the ratio measured/Gaussian is $0.64$–$0.72$ at $d = 3$ and $0.89$–$1.01$ on the dominant class, and at $d = 1$ the Gaussian term is negative (the HL secondary power there is below the leading term). The Gaussian spectrum is neither the measurement nor the HL side: **rejected** as the closed form of either.

## Verdict

- Measured side: $\sum E^2/Z = c\ln N$ with $c = 0.0195 \pm 0.001$ to 2–5 % on six odd-$n$ points at $q = 3, 5$, $q$-independent (**computed**); the local slope falls 25 % across the range, so no constant and no closed form (**computed**).
- HL side: the two-variable Ramanujan coefficients, the box-sum rule and the exact tail decomposition (**proved**, checked to $10^{-13}$); the secondary term is the finite part of a double-pole cancellation between composite moduli of degree $> n$ and the degenerate columns, the analogue of Montgomery–Soundararajan's constant (**heuristic** identification, sizes **computed**); its closed form is **open**: the obstacle is the lattice count of the five-modulus divisor expansion in the box, a small-value problem.
- Gaussian-spectrum closed form: **rejected** (table above).
- Open: the five-variable divisor expansion with exact box counts, evaluated at $(3,7), (3,9), (3,11)$ against fqr's $-0.018, -0.135, -0.206$.
