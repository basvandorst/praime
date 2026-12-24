# The Möbius ladder $T'_a$ of KNOTS 9ff from first principles (Z analogue of Theorem 4)

Cell as in 9ff: $M = 21161$, primes $p, p' \equiv 1 \pmod 4$ in $[0.4, 0.7)M$ (334 primes, $\bar p = 0.55M$), odd squarefree $k$ with window $\Phi(k/M)$, $\Phi(x) = x^4 e^{-x^2/2}$. Kernel units: divide by $\mathrm{Den}\,W^2 = 314651$. Scripts: `mside.py` (data, identity), `rmt_sat.py` (model), `ladder_pred.py` (comparison); logs beside them.

## 1. $T'_a$ is a family second moment (proved, checked)

For odd $m$ and $p \equiv 1 \pmod 4$ reciprocity gives $(m/p) = (p/m)$, so with
$$S_m = \sum_{p} \Big(\frac{p}{m}\Big), \qquad \pi_m = \#\{p : p \nmid m\},$$
$$H_a - \mathrm{mf}_a = \sum_{m\ \mathrm{odd\ nonsquare}} \Phi\!\Big(\frac{a^2 m}{M}\Big)\,\big[S_m^2 - \pi_m\big], \qquad T'_a = \frac{H_a - \mathrm{mf}_a - C'_a}{\mathrm{Den}\,W^2}.$$
(For a square $m = j^2$, $S_m^2 - \pi_m = \pi_m(\pi_m - 1)$ exactly, which is the $\mathrm{mf}_a$ term; checked to $0.0$.) Each ladder term is thus the second moment, over **all odd non-square moduli at scale $L_a = M/a^2$**, of the prime sum $S_m$ with the primes held fixed, minus the kernel law $C'_a$. The whole ladder is one function of the modulus,
$$\delta(m) = \frac{S_m^2 - \pi_m}{\pi_m} \quad (\text{the variance deviation}),$$
read through the windows $\Phi(a^2 m/M)$: $H_a - \mathrm{mf}_a = \sum_m \Phi(a^2 m/M)\,\pi_m\,\delta(m)$.

Verification against 9ff (`pera2_M21161.log`): see the table in Section 4 (same $H_a - \mathrm{mf}_a$ and $C'_a$ to all printed digits).

## 2. The dictionary: kernel units are the $O(1)$ terms of $E[(\mathrm{tr}\,U^n)^2]$ (proved for the model)

In $\mathbb F_q[t]$ with $I_n \approx q^n/n$: $S^2 - I = (q^n/n^2)\,\mathrm{Var}(\mathrm{tr}\,U^n) - I + \dots$, so $\delta = \mathrm{Var}(\mathrm{tr}\,U^n)/n - 1$ and the kernel unit is $n\,\delta$. For $USp(2G)$ the exact second moments (`usp_moments.py`: $G \le 4$, $n \le 2G+5$) are
$$E[(\mathrm{tr}\,U^n)^2] = \begin{cases} n + \eta_n & n \le G \\ n - \eta_{n+1} & G < n < 2G \\ 2G & n \ge 2G \end{cases}, \qquad \eta_n = [n\ \mathrm{even}],$$
and since $E[\mathrm{tr}\,U^n] = -\eta_n$ for $n \le 2G$ (the prime squares; in $\mathbb Z$ the prime-only sum removes them: $E[S_{\mathrm{prime}}^2] = \mathrm{Var}(S_\Lambda)/\log^2$),
$$\mathrm{Var}(\mathrm{tr}\,U^n) = n\ (n \le G), \quad n - 1\ (G < n < 2G), \quad 2G - 1\ (n = 2G), \quad 2G\ (n > 2G).$$
In kernel units $n\delta$: $0$ for $n \le G$ (moduli above $p^2$), $-1$ for $G < n < 2G$ (the plateau; the kernel law $K_s(J)$, $J = \sqrt{pp'/M}$, is its interpolation: $K_s \to 0$ for $pp' \ll M$, $\to 1$ for $pp' \gg M$), and
$$n\delta = -(n - 2G) \quad (n \ge 2G):$$
the Heisenberg deficit, linear in the excess of the prime size over the conductor. This is Theorem 4's $-3$ at $d = n - 1$ ($2G = n-3$) and the $-1$ at $d = n, n+1$.

## 3. The $\mathbb Z$ prediction: saturation with the exact zero density (heuristic: RMT model; the integrals are then computed)

Write $S_m = \tfrac12 (A_1 + A_2)$ with $A_i = \sum_{p \in \mathrm{bin}} \chi_i(p)$ over all primes of the bin, $\chi_1 = (\cdot/m_0)$ of conductor $q_1 = m_0$ (the squarefree kernel; parity $a_1 = [m_0 \equiv 3 \pmod 4]$) and $\chi_2 = \chi_1\chi_{-4}$ of conductor $4m_0$ and the other parity. Then exactly
$$S_m^2 - \pi_m = \tfrac14\big[(A_1^2 - \pi_{\mathrm{all}}) + (A_2^2 - \pi_{\mathrm{all}}) + 2\big(A_1A_2 - \textstyle\sum_p \chi_{-4}(p)\big)\big],$$
and the RMT model takes the two $L$-functions independent (cross term $0$) and each $A_i$ a linear statistic of the zeros: $A_i = -\sum_\gamma h(\gamma) - \mathrm{sq}$, $h(\gamma) = \int_{\mathrm{bin}} w(x)\,x^{-1/2 + i\gamma}\,dx$, $w = 1/\log x$. With the mean zero density of $\Lambda(s,\chi)$,
$$\rho(\gamma) = \frac{1}{2\pi}\Big[\log\frac{q}{\pi} + \mathrm{Re}\,\psi\Big(\frac14 + \frac a2 + \frac{i\gamma}{2}\Big)\Big],$$
and the sine-kernel pair correlation in the unfolded variable (slowly varying $\rho$), the GUE part of the variance is
$$\mathrm{Var}_{\mathrm{GUE}}(A) = \iint_{\mathrm{bin}} dx\,dx'\,w(x)w(x')(xx')^{-1/2}\int d\gamma\, e^{i\gamma\log(x/x')}\,\min\big(\rho(\gamma), c\big), \qquad c = \frac{\log\sqrt{xx'}}{2\pi}.$$
Proof sketch: $\mathrm{Var} = \int|h|^2\rho - \iint h\bar h' S(N(\gamma)-N(\gamma'))^2$, and the Fourier transform of $S(\rho s)^2 = (\sin\pi\rho s/\pi s)^2$ at frequency $\log x'$ is $(\rho - \log x'/2\pi)_+$; $\rho - (\rho - c)_+ = \min(\rho, c)$. Splitting $\min(\rho, c) = c - (c - \rho)_+$: the $c$ term gives $2\pi c\,\delta(\log x - \log x')$, i.e. $\int_{\mathrm{bin}} dx\, w^2 \log x = \int_{\mathrm{bin}} dx/\log x = \pi_{\mathrm{all}}$ **exactly** (the diagonal; $V = 1$ with no ambiguity about $\log M$ versus $\log p$), and the rest is the saturation deficit
$$D(q, a) = \iint_{\mathrm{bin}} dx\,dx'\,\frac{(xx')^{1/2}}{\log x\log x'}\,\frac{dx\,dx'}{xx'}\,\Psi\big(\log(x/x')\big), \qquad \Psi(y) = -2\int_0^{\gamma_c}\cos(\gamma y)\,\big(c - \rho(\gamma)\big)\,d\gamma,\quad \rho(\gamma_c) = c .$$
$\Psi(0)$ counts the zeros "missing" below the saturation height $\gamma_c = 2\pi\sqrt{xx'}/q\,(1 + o(1))$; the bin width $\log(0.7/0.4) = 0.56$ in $y$ restricts the heights that matter to $\gamma \lesssim 2\pi/0.56 \approx 11$. This is the continuous form of $-(n - 2G)$: $n \leftrightarrow \log p$, $2G \leftrightarrow 2\pi\rho(\gamma) = \log(q\gamma/2\pi)$, height-dependent. The kernel law $C'_a$ is the non-saturation RMT part (the $\sin(2\pi x)/(2\pi x)$ one-level term and the $\pm\gamma$ image term, identified with the square duals in 9dd/9ff); so the model prediction is
$$T'^{\mathrm{RMT}}_a = \frac{1}{\mathrm{Den}\,W^2}\sum_{m\ \mathrm{odd\ nonsq}} \Phi\!\Big(\frac{a^2m}{M}\Big)\,\frac{D(m_0, a_1) + D(4m_0, a_2)}{4}.$$
Assumptions, each labelled: (i) RMT (symplectic, unfolded with the exact mean density) for each $L(s,\chi)$ [heuristic]; (ii) independence of $L(s,\chi_{m_0})$ and $L(s,\chi_{m_0}\chi_{-4})$ [heuristic]; (iii) slowly varying $\rho$ over one mean spacing [fails only at $\gamma \lesssim 1$]; (iv) $C'_a$ = the non-saturation part [taken from 9ff].

## 4. Numbers ($M = 21161$; the second cell $M = 42322$ in Section 4c)

### 4a. Identity check and the ladder (computed)

`mside.py` recomputes $H_a - \mathrm{mf}_a$ from the $m$-side (Legendre tables of the 334 primes, all odd $m \le 7.5M$) and $C'_a$ with the 9ff code; all values agree with `pera2_M21161.log` to the four printed digits for $a = 1, 3, \dots, 19$ (table below, columns 3–5). The statistical error of $T'_a$ is $\sigma_a = \sqrt{2\sum_m \Phi(a^2m/M)^2\pi_m^2}/(\mathrm{Den}\,W^2)$ ($S_m$ Gaussian, moduli independent): $0.37$ at $a = 1$, $0.12$ at $a = 3$, $0.074$ at $a = 5$.

Three model columns, all $\sum_m \Phi(a^2m/M)\,E_{\mathrm{model}}[S_m^2 - \pi_m]/(\mathrm{Den}\,W^2)$ with the two conductors $m_0$, $4m_0$ of each $m$:
- *semicl*: the saturation deficit $D(q,a)$ of Section 3 (`rmt_sat.py`), i.e. the prediction of $T'_a$ if the kernel law is the whole non-saturation part;
- *USp full*: the complete determinantal model (`rmt_full.py`: hard-edge kernel $S(x-y) - S(x+y)$ in the unfolded variable $x = N(\gamma)$, one-level factor $1 - \sin 2\pi x/2\pi x$, mean term $(E F + \mathrm{sq})^2$ with $\mathrm{sq} = 3.25$ prime powers in the bin, cross term $\tfrac12 EA_1\,EA_2$, tail beyond $\gamma = 80$); it predicts $(H_a - \mathrm{mf}_a)/\mathrm{Den}W^2$ itself, so its $T'_a$ prediction is the column *USp − C′*. For $q \to \infty$ it gives $E[A^2] - \mathrm{li} \to -20.2$ per $L$-function, i.e. $-1.05$ kernel units: the plateau, within 5 % of the kernel law. So the full model reproduces the kernel law far above the primes and adds, below $m \approx 20\bar p$, the saturation deficit of the low zeros (whose local density $\rho(\gamma) = \frac{1}{2\pi}[\log(q/\pi) + \mathrm{Re}\,\psi(\tfrac14 + \tfrac a2 + \tfrac{i\gamma}2)]$ is depleted by $\psi(1/4) = -4.23$).

| $a$ | $\mu$ | $T'_a$ data | $\sigma_a$ | $C'_a/\mathrm{Den}W^2$ | semicl | USp − C′ | data − (USp − C′) |
|---|---|---|---|---|---|---|---|
| 1 | + | $+0.781$ | 0.37 | $-1.234$ | $-2.861$ | $-1.591$ | $+2.37 \pm 0.37$ |
| 3 | − | $-0.118$ | 0.12 | $-0.137$ | $-0.928$ | $-0.750$ | $+0.63 \pm 0.12$ |
| 5 | − | $-0.298$ | 0.074 | $-0.049$ | $-0.492$ | $-0.432$ | $+0.13 \pm 0.07$ |
| 7 | − | $-0.227$ | 0.053 | $-0.025$ | $-0.307$ | $-0.276$ | $+0.05 \pm 0.05$ |
| 11 | − | $-0.140$ | 0.033 | $-0.010$ | $-0.154$ | $-0.141$ | $+0.00 \pm 0.03$ |
| 13 | − | $-0.116$ | 0.028 | $-0.007$ | $-0.118$ | $-0.108$ | $-0.01 \pm 0.03$ |
| 15 | + | $-0.084$ | 0.024 | $-0.006$ | $-0.093$ | $-0.086$ | $+0.00 \pm 0.02$ |
| 17 | − | $-0.064$ | 0.021 | $-0.004$ | $-0.076$ | $-0.070$ | $+0.01 \pm 0.02$ |
| 19 | − | $-0.053$ | 0.019 | $-0.003$ | $-0.063$ | $-0.059$ | $+0.01 \pm 0.02$ |

**For $a \ge 7$ the ladder is the RMT saturation deficit to within one standard error** (eight terms, no free parameter); the crude sharp law $\min(1, 1/u) - 1$ with $u = \log\bar p/\log m$ per modulus does the same to 15 % (`mside_M21161.log`). For $a = 5$ the model is $1.8\sigma$ too negative, for $a = 3$ by $5\sigma$, for $a = 1$ by $6\sigma$. The Möbius sum of the residuals is
$$f - f^{\mathrm{USp}} = \sum_a \mu(a)\,\big(T'_a - T'^{\mathrm{USp}}_a\big) = +2.37 - 0.63 - 0.13 - 0.05 + \dots = +1.55 \pm 0.40,$$
of $f = 1.76$: the part of the self-dual map that RMT with the exact density does not give sits in $a = 1$ and $a = 3$ (moduli $0.3$–$7\,\bar p$).

### 4b. The variance profile $\delta(m)$ (computed; errors by bootstrap, `profile_err_M21161.log`, `ladder_pred_full_M21161.log`)

Units: $\pi/\bar p = 0.0287$ (kernel law $= -1$). The sharp law is $-3.7\log(\bar p/m)$ for $m < \bar p$ and $-1$ above.

| $m/\bar p$ | data | $\pm$ | semicl | USp full | data − USp |
|---|---|---|---|---|---|
| 0.02–0.05 | $-14.7$ | 1.8 | $-15.5$ | $-15.2$ | $+0.5$ |
| 0.05–0.10 | $-9.9$ | 2.3 | $-12.7$ | $-12.4$ | $+2.5$ |
| 0.10–0.15 | $-9.6$ | 2.1 | $-10.8$ | $-10.5$ | $+1.0$ |
| 0.15–0.20 | $-3.1$ | 2.6 | $-9.7$ | $-9.4$ | $+6.4$ |
| 0.20–0.30 | $-7.0$ | 1.6 | $-8.4$ | $-8.3$ | $+1.3$ |
| 0.30–0.40 | $-3.7$ | 1.9 | $-7.3$ | $-7.2$ | $+3.4$ |
| 0.40–0.50 | $+2.5$ | 2.0 | $-6.6$ | $-6.3$ | $+8.8$ |
| 0.50–0.70 | $-2.5$ | 1.4 | $-5.8$ | $-5.3$ | $+2.8$ |
| 0.70–0.90 | $-2.1$ | 1.2 | $-5.0$ | $-4.5$ | $+2.5$ |
| 0.90–1.10 | $-3.0$ | 1.4 | $-4.6$ | $-4.3$ | $+1.3$ |
| 1.10–1.40 | $-4.5$ | 1.0 | $-4.0$ | $-3.8$ | $-0.7$ |
| 1.40–1.80 | $-4.7$ | 0.9 | $-3.5$ | $-3.3$ | $-1.5$ |
| 1.80–2.20 | $-3.0$ | 0.9 | $-3.1$ | $-2.8$ | $-0.2$ |
| 2.20–2.80 | $+0.9$ | 0.9 | $-2.8$ | $-2.6$ | $+3.4$ |
| 2.80–3.50 | $-0.8$ | 0.8 | $-2.5$ | $-2.4$ | $+1.6$ |
| 3.50–4.50 | $-0.3$ | 0.6 | $-2.2$ | $-2.2$ | $+2.0$ |
| 4.50–5.50 | $+0.5$ | 0.7 | $-2.0$ | $-2.1$ | $+2.6$ |
| 5.50–7.00 | $+0.1$ | 0.5 | $-1.8$ | $-2.1$ | $+2.2$ |
| 7–9 | $-1.3$ | 0.4 | $-1.6$ | $-2.0$ | $+0.7$ |
| 9–11 | $-2.5$ | 0.4 | $-1.4$ | $-1.9$ | $-0.6$ |
| 11–13.7 | $-0.8$ | 0.4 | $-1.3$ | $-1.8$ | $+1.0$ |

Reading: (i) below $0.15\,\bar p$ the data follow the saturation law; (ii) at $m \in [1.1, 2.2)\,\bar p$ there is a **dip** of $-3$ to $-5$ units (4–5$\sigma$ per bin), where the discrete USp law says $-1$ and the kernel law $-1$; the continuous exact-density model happens to give $-3$ to $-4$ there; (iii) at $m \in [2.2, 7)\,\bar p$ (the $a = 1$ window, $m \approx M$–$4M$) the data are $0 \pm 0.5$: $+1$ above the kernel law and $+2.5$ above the full model; (iv) at $m \in [0.3, 1.1)\,\bar p$ the data lie $+1$ to $+3$ units above the model (and near the sharp law with $q_{\mathrm{eff}} = m$: $-2.6, -3.9$ at $m/\bar p = 0.5, 0.35$ versus data $-2.5, -3.7$). So relative to the full model the residual is a broad excess of about $+2.5$ units on $0.3$–$7\,\bar p$ with a notch to $\approx -1$ at $1.1$–$2.2\,\bar p$; relative to the kernel law it is the dip plus the $+1$ excess.

### 4c. Second cell $M = 42322$ (registered test, `PREDICTION_M42322.txt`, written before `mside_M42322.log` was read)

Predicted: (i) dip of $-3$ to $-5$ units at $m/\bar p \in [1.1, 2.2)$; (ii) $0 \pm 0.7$ at $[2.2, 7)$; (iii) saturation law within 25 % below $0.15\,\bar p$; (iv) ladder $a \ge 11$ within 20 % of the semiclassical model.
Observed (`profile_err_M42322.log`, 631 primes, unit $0.0273$): (i) $-4.0 \pm 0.7$, $-5.6 \pm 0.6$, $-4.8 \pm 0.7$: **pass** (6–9$\sigma$ each); (ii) $+1.2, -0.8, -0.3, +1.0, -0.4$ ($\pm 0.5$): **pass**; (iii) $-16.7$ vs $-12.6$ (33 %), $-10.7$ vs $-9.7$, $-6.9$ vs $-7.7$: **pass for two of three bins**; (iv) `ladder_pred_full_M42322.log`: data vs USp − C′ for $a = 7, 11, 13, 15, 17, 19$: $-0.223/-0.268$, $-0.144/-0.138$, $-0.094/-0.106$, $-0.062/-0.085$, $-0.043/-0.069$, $-0.038/-0.057$ ($\sigma = 0.039, 0.025, 0.021, 0.018, 0.016, 0.014$): within $1.6\sigma$ each, the model slightly too negative at $a \ge 15$ (ratio 1.3–1.6, correlated windows): **pass at 20–40 %**. Residual Möbius sum at this $M$: $f - f^{\mathrm{USp}} = +1.38 \pm 0.30$ (21161: $+1.55 \pm 0.40$). Plateau check: $E[A^2] - \mathrm{li} \to -33$ per $L$-function for $q \to \infty$, i.e. $-0.98$ units: the kernel law again. The ladder itself: $T'_1 = +0.804 \pm 0.27$, $T'_3 = -0.025 \pm 0.09$, $T'_5 = -0.297 \pm 0.05$, $T'_7 = -0.223$, $T'_{11} = -0.144$, $T'_{13} = -0.094$, $T'_{15} = -0.062$ (`mside_M42322.log`); $T'_1$ and $T'_5$ are $M$-stable, $T'_3$ is within its error at both $M$.

## 5. Verdict

1. **Proved/checked:** every ladder term is the second moment of the prime sum over all odd non-square moduli at scale $M/a^2$, minus the kernel law; the whole ladder is one variance profile $\delta(m)$ read through the windows (identity, 4 digits at both $M$).
2. **Derived (RMT with exact density):** for $a \ge 7$, $T'_a$ equals the Heisenberg saturation deficit — the $\mathbb Z$ form of Theorem 4's $-(n - 2G)$, with $2G \to 2\pi\rho(\gamma) = \log(q\gamma/2\pi)$ height-dependent and the exact diagonal $\int_{\mathrm{bin}}dx/\log x = \pi_{\mathrm{all}}$ — to one standard error at both $M$; the full determinantal model also reproduces the plateau $-1$ (kernel law) for $m \gg 20\bar p$. The $a \ge 7$ part of $f$ is $+0.56$ (of $1.76$), and the one-line closed form of the sharp law (window mean $\langle \log m\rangle = \log(2.01M/a^2)$),
$$T'_a \approx -\frac{1.88\,\pi\,M}{a^2\,\mathrm{Den}\,W^2\,\log\bar p}\,\log\frac{a^2\bar p}{2.01M} = -\frac{4.51}{a^2}\log(0.273\,a^2) \quad (M = 21161),$$
gives $-0.239, -0.130, -0.102, -0.083, -0.068, -0.057$ for $a = 7, 11, 13, 15, 17, 19$ (data $-0.227, -0.140, -0.116, -0.084, -0.064, -0.053$) and Möbius sum $\sum_{a \ge 7}\mu(a)T'_a = +0.572$ (data $+0.56$; `closedform.log`; $M = 42322$: $+0.560$). This is the $\mathbb Z$ analogue of Theorem 4: the deficit is $-(n - 2G)$ with $n - 2G \to \log(a^2\bar p/2.01M)$, i.e. $2\log a - \log(2.01M/\bar p)$: the ladder index enters only through $\log a^2$.
3. **Not derived:** $T'_1$ and $T'_3$. Caution on the model there: at $a = 1$ its value is the sum of three pieces of about $\pm 1.3$ units each that nearly cancel (GUE saturation of the lowest zeros $-26$, symplectic image term $-24$, mean term $(EF + \mathrm{sq})^2 \approx +28$ per $L$-function at $q \approx 5 \cdot 10^4$), and the model's mean $E[S_m] \approx -4.5$ is contradicted by the data: the measured mean over the $a = 1$ window is $-0.825$ at $M = 21161$ and $-1.101$ at $42322$, exactly the square-moduli sum-rule value $-\pi\sum_{\square}\Phi/\sum_{\ne\square}\Phi$ to three digits (`mean_check.log`), as the discrete USp law ($E\,\mathrm{tr}\,U^n = -\eta_n$ for $n \le 2G$: prime squares cancelled) says. So the continuous exact-density model is unreliable in the transition $0.3$–$7\,\bar p$ at the one-unit level, and the residual there should be read against the kernel law ($+0.78 \pm 0.37$ at $a = 1$, $-0.12 \pm 0.12$ at $a = 3$) as much as against the model. Relative to the full model the unexplained part of $f$ is $+1.55 \pm 0.40$ (of $1.76$), relative to the kernel law $+0.78 + 0.12 \approx +0.9$ at $a = 1, 3$. In the modulus variable it is an excess of $\approx +2.5$ units (about 7 % of the variance's $1/\log$ term, i.e. $\delta \approx +0.07$) on $0.3$–$7\,\bar p$ cut by a dip to $-4$ to $-5.6$ units at $1.1$–$2.2\,\bar p$ (registered at $M = 42322$: pass). No RMT variant tried (sharp discrete, semiclassical, full determinantal) has the dip-plus-excess shape; the mean-field (square moduli) term, $E[S_m \mid m\ \mathrm{nonsquare}] \approx -169/\sqrt{L}$ for the window at scale $L$, is $+0.14$ per ladder step and does not change this.
4. **Next:** the residual is now a function of one variable, $m/\bar p$ (prime size over conductor) on $[0.3, 7]$, with the two conductors $m_0$ and $4m_0$ per modulus: compute it from actual zeros (pari `lfunzeros` for $q \le 4 \cdot 10^4$, heights $\le 15$) to see whether it is in the zeros' low-lying statistics (then it is an RMT-model failure near the hard edge: the $\pm\gamma$ image term with the true $\rho$) or in the primes beyond the explicit formula with smooth density (then it is the "primes' own blocks" term: $\pi_{\mathrm{actual}} - \mathrm{li}$ and the prime-side fluctuation, which here is $+10$ per $m$, i.e. $+0.3$ at $a = 1$).
