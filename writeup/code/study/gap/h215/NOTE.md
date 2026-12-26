# h215 — where the logarithm of section 256 comes from

Registered 15:06 UTC 26 Dec 2026 (`PREDICTION.txt`), addendum registered 15:16 UTC (`PREDICTION2.txt`,
after the exploratory runs and before the confirmation run), hashes in `REGISTERED.sha256`.
Reference minimiser: h213's `core.py` (= h210's `safe.py`; `window.py`'s cap is defective, 253 item 5).
Protocol of section 256: random $Y$ over a span $\le 10^{-3}Y$, no grid commensurate with the periods,
standard errors over independent $Y$.

## 1. What was asked and what happened to my registered guess

Section 256 measured $\sum_\theta|B_\theta| = (0.189\pm0.0012)\,\mu\ln K_0$ and asked for the mechanism.
My registered guess (P1–P4) was the **Raabe multiplicity**: since 255 proved the collapse
$\sum_{x\in I}\psi(c_0-jx/k) = q\,\psi(kc_0)+{\rm tail}$ exactly, I predicted
$\sum_\theta|B_\theta|\approx\frac14\sum_{x\ \rm narrow}1/k_x$ and a logarithm from $\langle 1/k\rangle$.

**It is refuted, and cleanly** (`mass.py`, `bins.py`, `m1e8.json`, `b1e6/8/10.json`):

| claim | prediction | measured at $10^8$ |
|---|---|---|
| $\sum|B|\,/\,[\frac14\sum|I|/k]$ | $1.00\pm0.20$ | $\mathbf{0.55}$ (the three-factor law gives $0.893$ against $0.490$) |
| $|B_\theta|/q_\theta$ flat in $q$ | $0.25\pm0.05$, flat | $0.182, 0.131, 0.092, 0.073, 0.061$ for $q\in[2,3),[3,4),[4,6),[6,10),[10,\infty)$ |
| $k$ uniform on $(k_1,K_0]$ | $\langle1/k\rangle(K_0-k_1)/\ln(K_0/k_1)=1.0\pm0.3$ | $1.70$ |

$|B_\theta|$ is **flat in $q$** over $q\le6$ ($0.424, 0.446, 0.438, 0.449, 0.445$ at $10^8$): the Raabe
multiplicity does not scale the mass at all, which is the same fact as 255's $4.4\times$ overstatement by
the idealised sum. So P1–P4 fail; only the $\mathrm{corr}(|B|,q)\ge0.5$ clause survives ($0.62$).

## 2. The exact local structure (proved, verified to $1.8\cdot10^{-12}$)

On a passage, $n=\lfloor Y/x^2\rfloor$ is constant and $x\beta'_x = x(Y/x^2-n) = Y/x-nx$, so

$$\alpha_x=\{Y/x-nx\}\qquad\textbf{exactly.}$$

Verified: $\max|\alpha_x-\{Y/x-nx\}| = 1.82\cdot10^{-12}$ over all narrow columns of $200$ random $Y$
(`step.py`, `s1e8.json`). Hence with $\varphi(x)=Y/x-nx$, $\varphi'(x)=-Y/x^2-n\equiv-\beta'\pmod 1$ and
$\varphi''=2\gamma_x$, so for $h=x-x_0$

$$B_\theta=\sum_{0\le h<\ell}\psi\bigl(c+h\theta+\gamma h^2+O(\ell^3\gamma/x)\bigr),\qquad
\theta\equiv-\beta'\equiv-(j/k+\delta),$$

an arithmetic progression whose step sits near the rational $j/k$, with the quadratic term a genuine
perturbation: mean $\gamma\ell^2 = 0.0856$ at $10^8$ and the cubic term $\sim10^{-7}$.
(My first "drift" measurement, $62.7$ cycles, was an error — it compared the *fractional* $\beta'$ with
the *integer* label $n$; the corrected drift beyond $j/k$ is $\ell\delta\approx q\|k\beta'\|\approx1$ cycle.)

Two consequences kill two further candidate mechanisms. $\|\beta'\|$ is **uniform but bounded away from
zero** (10-bin histogram on $(0,\tfrac12)$: $0.0007, 0.121, 0.109, 0.127, 0.103, 0.113, 0.065, 0.142,
0.106, 0.114$) — the first bin is empty because a small $\|\beta'\|$ makes $k=1$ the minimiser and the
column is not narrow. So the truncation $\min(\ell,1/2\|\beta'\|)$ has no logarithm at its lower end, and
indeed $|B|/\min(\ell,1/2\|\beta'\|)$ is far from constant ($0.134, 0.128, 0.184, 0.373$ by $\|\beta'\|$ bin).

## 3. The mechanism (computed, confirmed out of sample)

The $m=1$ harmonic of the sawtooth dominates. With $D_1=\sum_{h<\ell}e(h\theta)$,
$|D_1|=|\sin(\pi j\ell/k)|/|\sin(\pi j/k)|$ and $1/|\sin(\pi j/k)|\approx k/(\pi\,j_{\min})$ for
$j_{\min}=\min(j,k-j)$ small, so

$$|B_\theta|\;\approx\;A'\,\frac{k_\theta}{j_{\min}(\theta)},\qquad
\sum_\theta|B_\theta|\;=\;\mu\cdot\frac P\mu\cdot A'\,\mathbb E\Bigl[\frac k{j_{\min}}\Bigr],\qquad
\mathbb E\Bigl[\frac k{j_{\min}}\Bigr]=c_{\rm sh}\cdot2\bigl(\ln\tfrac{\bar k}2+\gamma_{\rm E}\bigr).$$

**So the logarithm is a harmonic sum $\sum_{j\le k/2}1/j$ over the near-rationality classes of the AP
step** — not over the harmonics of the sawtooth, and not over the Raabe multiplicity.

*Class law* (`decomp.py`, `d1e6/8/10.json`): $|B|\cdot j_{\min}/k$ is constant across classes and scales —
$0.118, 0.105, 0.114$ ($10^6$); $0.152, 0.105, 0.113, 0.127, 0.120, 0.146, 0.137$ ($10^8$);
$0.140, 0.132, 0.124, 0.129, 0.123, 0.144, 0.164, 0.207$ ($10^{10}$) — i.e. within a factor $1.6$ of
$4/\pi^3 = 0.1290$ at fixed $Y$. The class masses themselves span an order of magnitude
($0.90$ at $j_{\min}=1$ against $0.40$ at $j_{\min}\in[8,12)$ at $10^{10}$), so the constancy of the product
is the content.

*Aggregate law* (`law2.py`, `N*.json` in sample, `C*.json` out of sample):

| $Y$ | $\mathbb E|B|$ | $\mathbb E[k/j_{\min}]$ | $A'$ | $R/{\rm harm}$ | $P/\mu$ | $\sum|B|/\mu$ | $\div\ln K_0^{\rm foot}$ |
|---|---|---|---|---|---|---|---|
| $10^6$ | $0.3840$ | $3.849$ | $0.09978$ | $1.326$ | $0.903$ | $0.3467$ | $0.19874$ |
| $10^7$ | $0.4358$ | $4.543$ | $0.09594$ | $1.291$ | $0.965$ | $0.4206$ | $0.19763$ |
| $10^8$ | $0.4892$ | $5.227$ | $0.09360$ | $1.256$ | $1.008$ | $0.4931$ | $0.19628$ |
| $10^9$ | $0.5491$ | $6.077$ | $0.09037$ | $1.246$ | $1.004$ | $0.5516$ | $0.19047$ |
| $10^{10}$ | $0.5740$ | $5.989$ | $0.09584$ | $1.138$ | $1.010$ | $0.5795$ | $0.18665$ |
| $10^8$ fresh | $0.4894$ | $5.229$ | $0.09360$ | $1.257$ | $1.005$ | $0.4920$ | $0.19583$ |
| $10^9$ fresh | $0.5466$ | $6.084$ | $0.08985$ | $1.248$ | $1.006$ | $0.5498$ | $0.18985$ |
| $\mathbf{10^{11}}$ **new** | $0.6224$ | $6.667$ | $0.09335$ | $1.119$ | $1.040$ | $0.6475$ | $0.18591$ |

$A' = 0.0937 \pm 0.0040$ over five decades and $0.0934$ at the unseen $10^{11}$: **Q1 holds out of sample.**
It lies between the leading $m=1$ value $2/\pi^3=0.0645$ and the $m$-summed estimate
$2/\pi^3\cdot\zeta(2)=0.106$, as it must if the $m\ge2$ near-resonances contribute; the exact constant is
**computed, not proved**. $c_{\rm sh}=R/{\rm harm}=1.25\pm0.07$ (Q2 holds; it drifts to $1.12$–$1.14$ at the
top, from the class shares, which favour small $j$: share$(j_{\min}=1) = 0.65, 0.41, 0.24$ at
$10^6, 10^8, 10^{10}$ against the uniform $2/\bar k = 0.41, 0.20, 0.11$).

## 4. What this says about 256's constant and about 48

$0.189$ is a composite, and it **drifts**: $0.1987, 0.1976, 0.1963, 0.1905, 0.1867, 0.1859$ at
$10^6\ldots10^{11}$ — $6.4$ % over five decades, monotone, and below $0.1867$ at $10^{11}$ exactly as
registered (**P5 and Q4 hold**). So section 256's single constant is scale-dependent at the $6$ % level:
the law is $\asymp\ln K_0$ with a slowly varying factor, because $\bar k/K_0$ itself falls
($0.41\to0.34$ from $10^8$ to $10^{10}$) and $c_{\rm sh}$ with it. The conclusion
$\omega(\log K_0)$ is untouched; the constant should be quoted as $0.19$ with a drift, not $0.1890\pm0.0012$.

**The useful part for 48.** The trivial bound is a harmonic series over $O(\log K_0)$ classes, class $j$
contributing $\propto1/j$, and the single class $j_{\min}=1$ carries $70, 55, 38$ % of it at
$10^6, 10^8, 10^{10}$ (contributions $0.2419$ of $0.3437$; $0.2701$ of $0.4897$; $0.2197$ of $0.5720$).
Each class is an exponential sum over the passages whose step sits at a *fixed* distance $j/k$ from an
integer — a decomposition of Theorem N's object into $\log$ many pieces of equal structure, which the
passage decomposition did not previously have. Saving $\omega(\log K_0)$ requires cancellation inside the
classes (or across them); the $j_{\min}=1$ class alone would buy a constant factor, not the logarithm.

## 5. Registered scoring

P1 refuted (ratio $0.55$); P2 refuted ($|B|/q$ falls like $1/q$, the mass is flat in $q$); P3 refuted
($1.70$); P4 refuted (the factorised law overshoots by $1.24$–$1.91$, and the factorisation itself is
an error: $k$ and $j_{\min}$ are anticorrelated, so $\mathbb E[k]\mathbb E[1/j_{\min}]\ne\mathbb E[k/j_{\min}]$);
**P5 holds** ($0.1963$ at $10^8$, drift $6.4$ % > 5 %). Of the addendum, **Q1, Q2, Q4 hold out of sample**,
Q3 holds in sample, **Q5 marginally fails** ($P/\mu = 1.040$ at $10^{11}$ against $1.00\pm0.03$).
By my own verdict rule item A is **not derived as registered**; the replacement mechanism of §3 is
established as **computed**, with its out-of-sample test passed.

## 6. Item B — untouched

Item A took the session. The Raabe-collapsed phase $2\sqrt{Yk(nk+j)}$ with Proposition 4.2's correction
carried through was not attempted; P6 is unscored. One observation from §1 that bears on it: the
idealised collapse overstates by $4.4\times$ *because* the mass is flat in $q$ while the collapse is
proportional to $q$ — so the $4.4$ is the price of the drift $\ell\delta\approx1$ cycle that destroys the
coherence between the $q$ periods, and a corrected collapse must carry that drift, not only $q(x)$.

## Files

`PREDICTION.txt`, `PREDICTION2.txt`, `REGISTERED.sha256`; `mass.py` (`m1e8.json`), `bins.py`
(`b1e6/8/10.json`), `model.py` (`mo1e8.json`), `step.py` (`s1e8.json`), `decomp.py` (`d1e6/8/10.json`),
`law.py` (`L1e6..1e10.json`), `law2.py` (`N1e6..1e10.json` in sample, `C1e8/1e9/1e11.json` out of sample).
