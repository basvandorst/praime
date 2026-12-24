# Lane C: the primes as a linking graph. Variance of real-character sums over primes against the conductor (23 December 2026, evening)

> **In short:** Take the first $N$ primes $p \equiv 1 \pmod 4$ and the symmetric sign matrix $L_{ij} = (p_i/p_j)$ (arithmetic topology: the Legendre symbol as linking number mod 2 of the knots $p_i$, $p_j$). Its spectrum is not that of a random sign matrix: the fourth moment of the scaled eigenvalues is $1.90$ against $2.00$ ($40$ sd at $N = 1200$), the edges sit at $\pm1.87$ instead of $\pm2$. The cause is the two-step overlap $M_{jk} = \sum_i L_{ij}L_{ik} = \sum_i \chi_{p_jp_k}(p_i)$, the sum of the real character of conductor $m = p_jp_k$ over the primes up to $P$: its mean square is $(1 - c/\ln P)\,N$ with $c = 1.04, 1.00, 1.00, 0.97$ at $N = 600, 1200, 2400, 4800$, and the deficit depends on $u = \ln m/\ln P$: about $0.78$ at $u = 1$–$1.4$, $0.95$ at $u = 1.9$, $1$ from $u \approx 3$. With moduli drawn independently of the primes the same profile appears: $g(1.3) = 0.751 \pm 0.023$, $g(1.6) = 0.836 \pm 0.026$, $g(2.2) = 0.921 \pm 0.028$, $g(3.0) = 1.010 \pm 0.031$. The explicit formula with GUE pair correlation predicts $g = 1$ for every $u > 1$ (the ramp reproduces the diagonal); below $u = 1$ it predicts the Hooley–Montgomery–Soundararajan value $u - (\gamma + \ln 2\pi)/\ln P$, which the data follow from $u = 0.7$. The deficit for $1 < u \lesssim 2.5$ is therefore a lower-order ($1/\ln P$) term of the quadratic family that is not in the baseline: computed, registered in part, not derived.

Labels: proved, computed, heuristic, classical (from memory unless a source is named). Code in [knots/](../knots/): `legendre_spec2.py` (spectrum and controls), `legendre_scaling.py` and `legendre_deficit.py` (profile in $u$ on the Legendre set; the $N = 4800$ run was a frozen test), `jacobi_profile.py` and `jacobi_profile2.py` (independent moduli; frozen tests). Logs next to the scripts.

## 1. Set-up

$p_1 < p_2 < \dots < p_N$ the primes $\equiv 1 \pmod 4$ from 5 on; $P = p_N$. $L_{ij} = (p_i/p_j)$, $L_{ii} = 0$; by quadratic reciprocity $L$ is symmetric (classical). Scaled eigenvalues $\lambda/\sqrt N$. Controls: (a) independent fair signs, symmetric, zero diagonal (40 draws); (b) the Jacobi matrix of $N$ random integers $\equiv 1 \pmod 4$ of the same size (characters without primality; 19 % zeros from common factors, so its normalisation differs).

Overlap: $M_{jk} = (L^2)_{jk} = \sum_{i \ne j,k} (p_i/p_j)(p_i/p_k) = \sum_i \chi_m(p_i)$ with $\chi_m = (\cdot/m)$ the Kronecker symbol of $m = p_jp_k$ (a primitive real character of conductor $m$, since $m \equiv 1 \pmod 4$). For fair signs $\mathbb E\,M_{jk}^2 = N - 2$. Define
$$g = \frac{\langle M_{jk}^2\rangle}{N - 2},\qquad u = \frac{\ln(p_jp_k)}{\ln P}.$$
Identity (proved): $\operatorname{tr}L^4 = N(N-1)^2 + \sum_{j \ne k}M_{jk}^2$, so the fourth spectral moment and the mean of $g$ are the same reading. The sum $\sum_{j\ne k}(M_{jk}^2 - (N-2))$ is the signed count of 4-cycles of the linking graph (products of four linking numbers around a square).

## 2. Spectrum (computed; `spec2.log`)

| $N$ | $P$ | $\lambda_{\max}$ | fair | $z$ | $m_4$ | fair | $z$ | mean $g$ | $z$ |
|---|---|---|---|---|---|---|---|---|---|
| 300 | 4481 | 1.867 | 1.947 | $-3.9$ | 1.866 | 1.985 | $-16$ | 0.881 | $-16$ |
| 600 | 9781 | 1.853 | 1.977 | $-7.7$ | 1.879 | 1.993 | $-20$ | 0.886 | $-20$ |
| 1200 | 21569 | 1.870 | 1.987 | $-8.3$ | 1.896 | 1.996 | $-40$ | 0.900 | $-40$ |

The Jacobi control (random integers) goes the other way: mean $g = 1.26, 1.32, 1.41$ (its squares and common factors add positive terms; cf. the Conrey–Farmer–Soundararajan transition term for $\sum_{m \le X}\sum_{n \le Y}(m/n)$, arXiv math/9903197, whose main term comes from squares). The primes have no squares, and their 4-cycle count is negative.

## 3. The deficit and its scaling (computed; `scaling.log`, `deficit4800.log`)

| $N$ | $\ln P$ | mean $g$ | $(1 - g)\ln P$ |
|---|---|---|---|
| 600 | 9.19 | 0.8864 | 1.044 |
| 1200 | 9.98 | 0.9001 | 0.997 |
| 2400 | 10.75 | 0.9069 | 1.002 |
| 4800 | 11.52 | 0.9159 | 0.969 (frozen window $[0.93, 1.07]$: pass) |

The deficit scales as $c/\ln P$ with $c \approx 1$; $c\sqrt P$-type scaling is excluded (it would give $0.69, 0.82, 1.04$ for the first three). The slow drift of $c$ ($1.04 \to 0.97$) is expected: $c$ is the average of a $u$-profile over the pair measure, which moves with $N$ (section 4), so $c = 1$ is not an identity.

Profile on the Legendre set (mean of $M^2/(N-2)$ in bins of $u$):

| $u$ | 1.0 | 1.1 | 1.2 | 1.3 | 1.4 | 1.5 | 1.6 | 1.7 | 1.8 | 1.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $N = 1200$ | 0.827 | 0.783 | 0.783 | 0.788 | 0.786 | 0.830 | 0.862 | 0.893 | 0.928 | 0.946 |
| $N = 2400$ | 0.817 | 0.774 | 0.794 | 0.789 | 0.813 | 0.828 | 0.859 | 0.894 | 0.930 | 0.949 |
| $N = 4800$ | 0.819 | 0.799 | 0.790 | 0.799 | 0.815 | 0.837 | 0.863 | 0.898 | 0.933 | 0.955 |

Stable in $u$ to $0.01$–$0.02$ across a factor 4 in $N$ (frozen test at $N = 4800$: within $0.03$ of $N = 2400$ at $u = 1.5$–$1.9$: pass). Row sums $s_j = \sum_i (p_i/p_j)$ (conductor $p_j \le P$, $u \le 1$): mean $-4.7, -5.7, -8.7, -10.8$, the Chebyshev bias toward non-residues (classical: the prime squares in the explicit formula; the size $-\sqrt P/\ln P \approx -20$ at $P = 46829$ is the right order), and mean $s^2/(N-1) = 0.63, 0.61, 0.70, 0.70$.

## 4. Independent moduli (computed; `profile.log`, `profile2.log`)

To remove the circularity of using the same primes as moduli and as summands: $N = 2400$ primes $q \equiv 1 \pmod 4$ up to $P = 46829$; moduli $m = pp'$ with $p, p'$ random primes $\equiv 1 \pmod 4$ independent of the $q$, $\ln m = u\ln P$ (split at a random fraction $0.35$–$0.65$); for $u \le 1$ prime moduli $m = p \approx P^u$. $g(u) = \langle S_m^2\rangle/N$, $S_m = \sum_q (q/m)$.

| $u$ | 0.5 | 0.7 | 0.9 | 1.0 | 1.3 | 1.6 | 1.9 | 2.2 | 2.4 | 3.0 |
|---|---|---|---|---|---|---|---|---|---|---|
| $g$ (2000 moduli at 1.3–3.0, 300 at $u \le 1$) | 0.469 | 0.489 | 0.695 | 0.794 | 0.751 | 0.836 | 0.965 | 0.921 | 0.957 | 1.010 |
| se | 0.026 | 0.030 | 0.061 | 0.068 | 0.023 | 0.026 | 0.030 | 0.028 | 0.030 | 0.031 |
| baseline (section 5) | 0.275 | 0.475 | 0.675 | 0.775 | 1 | 1 | 1 | 1 | 1 | 1 |

Frozen rules of `jacobi_profile2.py`: $g(1.3), g(1.6) < 0.9$ pass; $g(1.9) \in [0.88, 0.99]$ pass; $g(3.0) = 1 \pm 0.03$ pass; $g(2.4) = 1 \pm 0.03$ **fail** ($0.957$, $1.4$ se below 1; and $g(2.2) = 0.921$ is $2.8$ se below 1). So the deficit persists past $u = 2$ and is gone by $u = 3$; the earlier guess of a sharp end at $u = 2$ was wrong. Mean $S_m$ at $u > 1$ is $0 \pm 1$ (no bias when the modulus exceeds the range of the primes; classical: orthogonality over the moduli), while at $u \le 1$ it is $-22, -18, -14$ (Chebyshev).

## 5. Baseline from the explicit formula (heuristic; classical ingredients)

Write $S^w_m = \sum_{q \le x}\chi_m(q)\ln q = -\sum_\rho x^\rho/\rho - \sqrt x + \dots$ (the $-\sqrt x$ is the prime-square term, which gives the Chebyshev mean). Random-walk value of $\langle (S^w)^2\rangle$: $\sum_{q\le x}\ln^2 q \approx x\ln x$. Under GRH, $\rho = \tfrac12 + i\gamma$, the zero sum has mean square $x\,[\sum_\gamma \tfrac1{1/4+\gamma^2} + \text{off-diagonal}]$. Diagonal: with zero density $\ln m/2\pi$ per unit height, $\sum_\gamma 1/(1/4 + \gamma^2) \approx \ln m$ (the exact Hadamard value is $\ln(m/\pi) + O(1)$). Off-diagonal with GUE pair correlation $1 - (\sin\pi d s/\pi d s)^2$, $2\pi d = \ln m$: $-\ln m\,(1 - \ln x/\ln m)_+$. Hence

$$\langle (S^w)^2\rangle \approx x\cdot\begin{cases}\ln m - c_0, & \ln m \le \ln x\ (u \le 1)\\ \ln x, & \ln m > \ln x\ (u > 1)\end{cases}$$

i.e. $g(u) = u - c_0/\ln P$ for $u \le 1$ (the Hooley–Montgomery–Soundararajan variance of primes in progressions, $c_0 = \gamma + \ln 2\pi = 2.4151$ for prime modulus; classical, Montgomery–Soundararajan 2004, Friedlander–Goldston 1996 for the range) and $g(u) = 1$ for $u > 1$: for a conductor beyond the range of the primes the ramp of the form factor reproduces the diagonal exactly. Converting weighted to unweighted sums and to the $1 \bmod 4$ half does not change these ratios (both sides scale alike; checked only to first order). For $u \le 1$ the data follow the baseline from $u = 0.7$ ($0.489$ vs $0.475$, $0.695$ vs $0.675$, $0.794$ vs $0.775$; at $u = 0.5$ the modulus is $216$ and the asymptotic does not apply). For $u > 1$ the data sit $0.05$–$0.25$ below the baseline until $u \approx 2.5$.

Proved side remark: for a prime modulus $p > P$ the mean over **all** non-trivial characters of $|\sum_q \chi(q)|^2$ is $N - N^2/(p-1)$ exactly (orthogonality: each class holds at most one prime), i.e. $1 - O(P^{1-u}/\ln P)$. The deficit is therefore a property of the real character alone (the symplectic family), not of the mean over characters.

## 6. What it is and what it is not

- Not a bias: the mean of $S_m$ is $0 \pm 1$ at $u > 1$; the deficit is a reduction of the variance, i.e. a negative correlation $\sum_{q \ne q'}\langle\chi_m(qq')\rangle_m < 0$ between pairs of primes and the family of moduli. In the Legendre set this is the negative signed 4-cycle count of the linking graph.
- Size: relative $c(u)/\ln P$ with $c(1) \approx 2.4$ (matching $c_0$ continuously across $u = 1$), $c(1.3) \approx 2.7$, $c(1.6) \approx 1.8$, $c(1.9) \approx 0.5$, $c(2.2) \approx 0.85$, $c(3) \approx 0$ (from the independent-moduli run; errors $0.25$–$0.33$ on each $c$).
- Candidate explanation (heuristic, not derived): the lower-order terms of the pair correlation of the quadratic family (Bogomolny–Keating's $\Phi_{\rm diag}$ and the prime-square terms of the symplectic one-level density) correct the ramp at times $\ln x$ between $\tfrac13\ln m$ and $\ln m$; equivalently, the shifted second moment of $L(s, \chi_m)$ over the family with the coefficients restricted to primes (ratios conjecture for the symplectic family). A derivation must give $c(u)$ with $c(1) = \gamma + \ln 2\pi$ and $c \to 0$ by $u \approx 3$.
- Prior art: not searched beyond two web searches. Found and relevant: Conrey–Farmer–Soundararajan 2000 (transition mean values for the integer double sum; squares give the main term), Montgomery–Soundararajan 2004 and Friedlander–Goldston 1996 (variance for $q \le x$), Leung arXiv 2402.07941 (moments for $q$ up to $x$, nothing for $q > x$), Fiorilli 2013 on the range of Hooley's conjecture. No source found for the variance of a real-character prime sum with conductor between $x$ and $x^3$, nor for the spectrum of the Legendre matrix of primes. Status: "ours, prior art not checked in print".

## 7. Registered and open

Frozen before the runs and passed: deficit$\cdot\ln P \in [0.93, 1.07]$ at $N = 4800$; profile stable to $0.03$; $g(1.3), g(1.6) < 0.9$; $g(1.9) \in [0.88, 0.99]$; $g(3.0) = 1 \pm 0.03$. Failed: $g(2.4) = 1 \pm 0.03$ (the end of the deficit is later than $u = 2$).

Next: (1) derive $c(u)$ from the ratios conjecture for the quadratic family and test it on fresh moduli at $u = 1.2, 1.5, 2.0, 2.5$; (2) the same measurement for the family of all fundamental discriminants (not only $pp'$) and for primes $3 \bmod 4$ with the Kronecker symbol; (3) the triple linking (Rédei symbols) of prime triples, not started.

## 8. Mechanism runs (computed; `mechanism.log`, `mechanism2.log`, `cubic.log`, `bigP.log`)

All at $N = 2400$, $P = 46829$ unless stated; frozen rules in the script headers.

- **Prime conductors show the same deficit.** $m = p$ prime near $P^u$, 1500 moduli per $u$: $g = 0.832 \pm 0.032$, $0.840 \pm 0.029$, $0.921 \pm 0.036$, $0.956 \pm 0.035$ at $u = 1.3, 1.6, 2.0, 2.5$. The frozen window $g(1.3) \in [0.70, 0.82]$ was missed by $0.01$ (0.4 se); $g(2.5) \in [0.9, 1.0]$ passed. So the effect belongs to the real character of conductor $m$, not to the two-prime structure.
- **Flat in the split of $m = pp'$** at $u = 1.3$: $f = \ln p/\ln m = 0.15, 0.30, 0.50$ give $g = 0.831 \pm 0.028$, $0.836 \pm 0.030$, $0.863 \pm 0.032$ (pass). A factor below $P$ does not matter.
- **Unitary control: no deficit.** Cubic characters mod primes $p \equiv 1 \pmod 3$ near $P^u$ (600 moduli per $u$), same primes $q$: $g = 0.999 \pm 0.039$, $1.027 \pm 0.042$, $0.983 \pm 0.039$ at $u = 1.3, 1.6, 2.0$ (pass). The deficit is a property of the symplectic (real-character) family.
- **Where the negative correlation sits** ($u = 1.3$, $m = pp'$, $f = 0.5$, 1500 moduli; $C_{qq'} = \langle\chi_m(q)\chi_m(q')\rangle$, $\sum_{q\ne q'}C/N = -0.230$): it is spread over all pairs with $\ln(qq')/\ln m \ge 0.8$ (per-pair means $-10^{-5}$ to $-10^{-3}$, each bin 5–10 se below 0; bins below $0.8$ are at or above 0), with the largest pairs ($\ln qq' \ge 1.5\ln m$) carrying $-0.086$ alone. The small primes $q \le P^{0.6}$ each have row sum $\sum_{q'}C_{qq'} \approx -1$ to $-1.6$ (about 10 % of the total). So this is a collective (rigidity-like) reduction of the variance, not a few special pairs: the distribution of $S_m$ is narrower than a random walk.
- **Scaling with $P$** (frozen H1 "deficit $= c(u)/\ln P$" against H2 "deficit constant"): at $P = 1.2\cdot10^6$, $N = 46429$, 2000 moduli per $u$: $g(1.3) = 0.801 \pm 0.025$, $g(1.6) = 0.844 \pm 0.027$; H1 predicted $0.809, 0.874$ ($\chi^2 = 1.3$), H2 $0.751, 0.836$ ($\chi^2 = 4.0$). Leaning H1; the registered decision rule (other hypothesis beyond $\chi^2 = 6.25$) is not met: undecided.

Reading (heuristic): a symplectic-family effect of relative size $c(u)/\ln P$ for $P < m < P^{2.5}$ with $c$ continuous across $u = 1$ with the Hooley–Montgomery–Soundararajan constant. The natural source is the off-diagonal main term of the second moment of the quadratic family (Poisson summation over the moduli, as in Soundararajan's and Young's second moments), whose dual conductor runs to $P^{2-u}$. In $\mathbb F_q[t]$ the same quantity is a finite computation (next section of the plan: `fq_quadratic/`).

## Rerun
```
cd writeup/code/study/knots
(ulimit -v 1200000; timeout 1500 nice ../../../../.venv/bin/python3 legendre_spec2.py 300 600 1200)
(ulimit -v 1200000; timeout 1700 nice ../../../../.venv/bin/python3 legendre_deficit.py 4800)   # about 6 min
(ulimit -v 1200000; timeout 1700 nice ../../../../.venv/bin/python3 jacobi_profile2.py 2400 2000)  # about 10 min
```

## 9. The $\mathbb Z$ twin of the $\mathbb F_q[t]$ identity: complete family of squarefree conductors (derivation; test registered)

> **State at 07:45 UTC, 24 Dec (read this first; the 03:10 state is superseded).** Family: odd squarefree conductors $k$, smooth weight $\Phi(k/M)$, $M = P^u$; $S_k = \sum_{p \le P}(p/k)$ (Jacobi), with or without the restriction $p \equiv 1 \pmod 4$. **Variance law (complete):** $\mathbb E[S_k^2] = \sum_p a_p - \sum_{p \ne p'}(pp')^{-1/2}\,\mathcal K_{pp'}(\sqrt{pp'/M}) + \mathrm{Rem}$, $a_p = 1 - 1/(p+1)$, with two kernels and no fitted constant: for $pp' \equiv 1 \pmod 4$ the cosine kernel $K$ (9b, corrected in 9m: dual squares $-2K$, odd-conductor refund $+K$; plateau $K \to 1$); for $pp' \equiv 3 \pmod 4$ the even kernel $K_{\rm mix}$ of conductor $4pp'$ (fact 2105) plus, within a class $k \equiv c \pmod 4$, $\pm K_{\rm odd}$, the sine-transform kernel of the odd character $\chi_{-pp'}$ (9o, fact 2107; no plateau). Mechanism = Gao 2008 (9j), the finite-conductor kernels and the class structure are ours. **Distribution:** $S_k$ is Gaussian to $|\kappa_4|/\sigma^4 < 0.015$ in the single class (9h) and the tails to $3\sigma$ follow (9i); over all odd primes the two classes have different variances and within-class mixed cumulants $\kappa_{31}, \kappa_{13}, \kappa_{22}$ of size $0.1$–$0.3\,\sigma^4$ remain unexplained (9o, loop 40). **Registered tests (all committed before the data run):** 9b window $m = 6$ (5/5, $0.0014$), primes $3 \bmod 4$ (5/5, $0.0023$), 9d profile at $P = 4993$ (4/4), mixed kernel at $P = 1499$ (3/3), full variance all odd primes at $P = 2999$ (9/9, $< 10^{-3}N$), tails at $P = 2477$ (variance $0.6\,\%$, tails $1$–$7\,\%$), $\log L$ proxy at $P = 2477$ (3/4, the failure at $u = 0.8$ is the zeros regime), all-primes tails at $P = 1999$ (variance pass, tails fail → class split), class variances at $u = 1.6$ (2/2, $0.3\,\%$); **registered failures:** quadruple cumulant (9h, $100\times$), mixed-class first attempt (9f, factor 2, resolved in 9g/9m). **Against $L$-values:** kernel = main term of the variance of the prime part of $\log L(\tfrac12)$ (9l; correlation $0.64$ with the true values), but only $20\,\%$ of the off-diagonal second moment of $L(\tfrac12,\chi_k)$ itself (9n). **Open:** within-class cumulants (non-square frequencies), the $P$-independent excess $+0.04$ at $u = 1.2$, the error terms of the conditional proposition 9k. Facts 2103–2107.

The $\mathbb F_q[t]$ theorems concern the complete family of squarefree conductors of a given degree, while every $\mathbb Z$ measurement above used two-prime conductors $m = p_1p_2$ (fine profile in `knots/fine_profile.log`: the deficit in units of $W^2/N$, $W = \sum_{p \le P} p^{-1/2}$, is $\approx 0.8$–$1.0$ for $u \le 1.4$, $\approx 0.6$ for $u = 1.5$–$1.7$, $\approx 0.3$ for $1.8$–$2.0$, and $0$ from $u = 2.1$). The honest twin is the complete family. Take odd squarefree $k$ with weight $\Phi(k/M)$, $\Phi(x) = x^4e^{-x^2/2}$, $M = P^u$, and $g = \mathbb E[S_k^2]/\mathbb E[N_k]$ with $S_k = \sum_{p \nmid k}(p/k)$ over the primes $p \equiv 1 \pmod 4$, $p \le P$. Then exactly
$$g - 1 = \frac{1}{\mathrm{Den}}\sum_{a\ \mathrm{odd}}\mu(a)\big[E(a^2/M) - E_2(2a^2/M)\big],\qquad E(\alpha) = \sum_{b \ge 1}\Phi(\alpha b)\,\Psi(b),\quad \Psi(b) = S_b^2 - N_b,$$
($k = a^2b$; $E_2$ carries the factor $(pp'/2) = (2/p)(2/p')$ from the even $b$; $\mathrm{Den} = N\sum_k\mu^2(k)\Phi(k/M) = N\frac{4}{\pi^2}M\cdot 3\sqrt{\pi/2}$). For $a$ small the $b$-sum is long and Poisson summation (the character $(pp'/\cdot)$ is primitive and even with Gauss sum $\sqrt{pp'}$) gives
$$E(\alpha) = \frac1\alpha\sum_{\ell \ge 1}\sum_{p \ne p'}\frac{(\ell/pp')}{\sqrt{pp'}}\,\hat\Phi\Big(\frac{\ell}{\alpha pp'}\Big),\qquad \hat\Phi(y) = \sqrt{2\pi}\,e^{-z^2/2}(z^4 - 6z^2 + 3),\ z = 2\pi y;$$
for $a$ large the $b$-sum is short and is summed directly from the tabulated $\Psi(b)$, $b \le 4P$ (the Hooley–Montgomery–Soundararajan regime, here exact). This is the $\mathbb Z$ form of identity (1) of `FQ_QUADRATIC_23DEC.md`: the squarefree sieve is $\sum_a\mu(a)$ (there $1/L(u^2,\chi_0)$), the functional equation is Poisson (there $c^{\ast}_{2n-2-j} = q^{n-1-j}c^{\ast}_j$), the dual moduli are the frequencies $\ell$ (there the polynomials $h$ of degree $2n+1-d$).

*Where the deficit comes from.* The square frequencies $\ell = j^2$ have $(j^2/pp') = 1$, so they contribute $\frac{2M}{a^2\sqrt{pp'}}\sum_{j \ge 1}\hat\Phi\big(j^2M/(a^2pp')\big)$ per pair. By Euler–Maclaurin $\sum_{j \ge 1}F(j/J) = J\int_0^\infty F - \tfrac12 F(0) + O(1/J)$ with $J = a\sqrt{pp'/M}$: the $J$-term carries $\sum_a\mu(a)/a = 0$ and cancels, the boundary term gives $-\tfrac12\hat\Phi(0)\sum_a\mu(a)/a^2\cdot\frac{2M}{\sqrt{pp'}}$, i.e. after dividing by $\mathrm{Den}$ exactly $-\frac1N\sum_{p \ne p'}(pp')^{-1/2} = -W^2/N$ when $J \gg 1$ for all relevant $a$ (that is $u < 2$ by a margin). **Each pair of primes contributes $-1/\sqrt{pp'}$: the literal $\mathbb Z$ avatar of the $\mathbb F_q[t]$ top step, where each pair contributes $-1/|f| = -1/\sqrt{|f||f'|}$ and the deficit is $(I_n-1)/(q^n-1)$.** For $u \ge 2$ the $j$-sums have $O(1)$ terms and the deficit decays smoothly (no Euler–Maclaurin regime). The non-square frequencies give $\sum_{p \ne p'}(\ell/pp')(pp')^{-1/2} = |\sum_p \chi_\ell(p)p^{-1/2}|^2 - \sum_p 1/p < 0$, the Hooley–Montgomery–Soundararajan correction, growing toward $u = 1$.

Registered test: `knots/zsq_predict.py` (prediction, all pieces exact up to $\ln D$ bins of width $0.05$ and the neglect of $p \mid a$ for $a > a_{\mathrm{split}}$) against `knots/zsq_measure.py` (4000 conductors per $u$, $P = 5\cdot 10^4$, seed 7), $u = 1.2, 1.4, \dots, 2.4$ ($2.8$ as a control). Rule: pass if every point is within $2\,\mathrm{se}$ and $\chi^2 < 2\times$ points. The measurement was run before the prediction finished and not looked at until the prediction was printed.

**Result (24 Dec 2026, `knots/zsq_predict.log` vs `knots/zsq_measure.log`, $P = 49993$, $N = 2549$, $W^2/N = 0.2615$).** Order of events, stated plainly: the measurement script was written and run first; the prediction script was written independently but crashed (an array-length constant), and my combined shell command printed the measurement anyway, so I saw the data before the prediction existed. After that two mechanical fixes were made (the length constant; a factor $(pp')^{-1/2}$ that had been applied twice, once in the pair table and once in the kernel) and nothing else. The run reports two different split points between the Poisson and the direct evaluation as a numerical self-check.

| $u$ | prediction (split 1) | prediction (split 2) | measured | se | $z$ |
|---|---|---|---|---|---|
| 1.2 | 0.7772 | 0.7786 | 0.7918 | 0.0167 | $+0.9$ |
| 1.4 | 0.8109 | 0.8337 | 0.8020 | 0.0175 | $-0.5$ / $-1.8$ |
| 1.6 | 0.8695 | 0.8855 | 0.8741 | 0.0194 | $+0.2$ / $-0.6$ |
| 1.8 | 0.9556 | 0.9563 | 0.9724 | 0.0223 | $+0.8$ |
| 2.0 | 0.9994 | 0.9996 | 1.0067 | 0.0220 | $+0.3$ |

(Measured also $1.024 \pm 0.023$ at $u = 2.2$, $0.988 \pm 0.022$ at $2.4$, $1.013 \pm 0.022$ at $2.8$; the prediction there is $1$ to four digits.) All five points within $1$ se of the first split and within $2$ se of both; the spread between the splits ($0.02$ at $u = 1.4$) measures the $\ln D$-binning error. No fitted constant anywhere: the input is the primes to $P$, the window, and the Legendre symbols. Reading: the deficit of the complete squarefree-conductor family is $W^2/N$ times a kernel that is $\approx 0.8$ at $u = 1.2$–$1.4$ (the Euler–Maclaurin value $1$ minus the direct-part and non-square corrections), $0.5$ at $1.6$, $0.17$ at $1.8$ and $0$ from $u = 2$, exactly where $J = P^{1-u/2}$ falls to order one.

Status: **derived and confirmed, re-registration owed** because of the broken order. The re-registration is set up as a genuinely new test: window $\Phi(x) = x^6e^{-x^2/2}$ (new $\hat\Phi$, new sampling law $x = \sqrt{\chi^2_7}$), new points $u = 1.1, 1.3, 1.5, 1.7, 1.9$, new seed; prediction printed first (`zsq_predict_m6.log`), measurement after (`zsq_measure_m6.log`). Caveat on what is prime-specific: the term $W^2/N$ itself follows from reciprocity and Poisson for any set of squarefree integers $\equiv 1 \pmod 4$; the primes enter through $W^2/N = (\sum p^{-1/2})^2/\pi(P)$, the profile in $u$ (the small-moduli distribution, i.e. the direct part) and, in $\mathbb F_q[t]$, the Hecke traces.

**Re-registration result (24 Dec 2026).** Prediction committed first (`knots/zsq_predict_m6.log`, commit e4b2ce51), measurement after (`knots/zsq_measure_m6.log`, window $x^6e^{-x^2/2}$, seed 11, 4000 conductors per point, $P = 49993$). Rule fixed in advance: every point within $2$ se of the prediction and $\chi^2 < 2 \times$ points.

| $u$ | prediction (split 1 / 2) | measured | se | $z$ (nearest split) |
|---|---|---|---|---|
| 1.1 | 0.7728 / 0.7728 | 0.7531 | 0.0160 | $-1.2$ |
| 1.3 | 0.7945 / 0.7991 | 0.8076 | 0.0174 | $+0.5$ |
| 1.5 | 0.8420 / 0.8768 | 0.8062 | 0.0179 | $-2.0$ |
| 1.7 | 0.9174 / 0.9224 | 0.9463 | 0.0212 | $+1.1$ |
| 1.9 | 0.9952 / 0.9957 | 0.9974 | 0.0223 | $+0.1$ |

$\chi^2 = 7.0$ for $5$ points: **PASS**. The weakest point is $u = 1.5$, where the two evaluation splits also differ most ($0.035$): the $\ln D$-binning of the Poisson sum is the limiting numerical error there, not the derivation. Status of the Z twin: **derived from first principles and confirmed by a registered parameter-free prediction** on a new window and new points. Open: a run at $P = 2 \cdot 10^5$ (finer bins) to settle $u = 1.5$; the $\mathbb F_q[t]$-style exactness is not available over $\mathbb Z$, so this stays a law with an error term, not an identity.

**Correction and third registration (24 Dec 2026, 22:30).** The "split 2" columns above used a split point below the validity threshold of the direct sum (which runs over $b \le 4.2P$ and is exact only for $a \ge 1.3\,P^{(u-1)/2}$), so their spread was a truncation artefact, not binning. With both splits valid ($1.35\times$ and $2.5\times$ the threshold) the predictions agree to $0.005$. Third test, at $P = 10^5$ ($N = 4783$, $W^2/N = 0.2433$), bins $h = 0.02$, window $x^4e^{-x^2/2}$, points $u = 1.4, 1.5, 1.6$, prediction committed first (`knots/zsq_predict_P1e5.log`):

| $u$ | 1.4 | 1.5 | 1.6 |
|---|---|---|---|
| prediction (splits 1.35 / 2.5) | 0.8019 / 0.7964 | 0.8371 / 0.8326 | 0.8695 / 0.8670 |

Measurement to follow with 8000 conductors per point, seed 13 (`knots/zsq_measure_P1e5.log`); same rule (every point within 2 se, $\chi^2 < 6$).

**Third test result** (`knots/zsq_measure_P1e5.log`, seed 13, 8000 conductors per point): $u = 1.4$: $0.8093 \pm 0.0128$ ($z = +0.6$); $u = 1.5$: $0.8299 \pm 0.0131$ ($z = -0.5$); $u = 1.6$: $0.8633 \pm 0.0138$ ($z = -0.5$). $\chi^2 = 0.4$ for $3$ points: **PASS**. With the error halved and a second $P$, the $u = 1.5$ tension of the second test is gone. Summary of the Z-twin law: three registered tests (two clean), two values of $P$, two windows, eleven points, no fitted constant; the deficit is $W^2/N$ times a kernel in $u$ computed from the primes alone. Status: confirmed law; referee and formal prior-art gate owed; a proof of the error term is open.

**Independent exact check (24 Dec 2026, 02:12 UTC; `zsq_exact.py`, logs `zsq_exact400.log`, `zsq_exact2000.log`, `zsq_exact10000.log` against `zsq_predict2000.log`, `zsq_predict10000.log`).** The agents that would have refereed this section are blocked, so the referee is a second, independent computation: `zsq_exact.py` evaluates $g(u) = \mathbb E[S_k^2]/\mathbb E[N_k]$ by a plain weighted sum over **every** odd squarefree $k \le 7.5M$ (no Poisson, no Möbius split, no sampling; Legendre tables and reciprocity only), at $P = 397$, $1997$, $9973$. Against the registered prediction script run at the same $P$:

| $P$ | $u$ | exact | predicted (two splits) |
|---|---|---|---|
| 1997 | 1.2 | 0.7419 | 0.7427 / 0.7488 |
| 1997 | 1.4 | 0.7975 | 0.7995 / 0.8010 |
| 1997 | 1.6 | 0.8847 | 0.8853 / 0.8856 |
| 1997 | 1.8 | 0.9793 | 0.9795 / 0.9795 |
| 1997 | 2.0 | 0.9990 | 0.9991 / 0.9991 |
| 9973 | 1.2 | 0.7592 | 0.7564 / 0.7714 |
| 9973 | 1.4 | 0.8009 | 0.8006 / 0.8035 |
| 9973 | 1.5 | 0.8331 | 0.8331 / 0.8343 |
| 9973 | 1.6 | 0.8722 | 0.8724 / 0.8726 |

Agreement to $10^{-3}$ at every point with $u \ge 1.4$ (14 points, two values of $P$); at $u \le 1.3$ the prediction's own split dependence ($0.005$–$0.015$) is the limit, not the exact value. The Poisson formula is therefore exact as implemented, and the three registered sampling tests at $P = 5\cdot 10^4$ and $10^5$ measured a quantity whose prediction is validated by enumeration. Status upgraded: **confirmed law, independently checked**; prior-art gate still owed (HMS and the smoothed Legendre-matrix literature), error-term proof open.

*Profile in $J = P/\sqrt M = P^{1-u/2}$ (empirical, from the exact runs).* The kernel $(1 - g)N/W^2$ at the four values of $P$ (397, 1997, 9973 exact; $10^5$ measured) read against $J$: $J \approx 10$: $0.62, 0.56, 0.54, 0.55$; $J \approx 6.5$: $0.48, 0.45, 0.41$; $J \approx 4.5$: $0.37, 0.32$; $J \approx 3$: $0.26$ ($J = 3.3$), $0.20$ ($3.1$), $0.17$ ($2.95$, $P = 5\cdot10^4$); $J \to 1$: $0.003$ at all $P$. The kernel is to first approximation a function of $J$ alone (the Euler–Maclaurin variable of section 9), with a slow downward drift of about $0.03$–$0.05$ per decade of $P$ at fixed $J$; it is not a universal function of $J$, consistent with the derivation, in which the non-square frequencies carry the primes' small-moduli distribution. What is fixed is the location of the step: $g \to 1$ exactly where $J$ falls to order one, independently of $P$.

### 9b. The kernel in closed form (24 Dec 2026, 02:25 UTC; `zkernel_theory.py`, `zkernel_theory.log`, `zkernel_theory_P1e5.log`; registered test `zkernel_m6_predict.log` → `zsq_exact2000_m6.log`)

*Derivation (the same Poisson argument as in section 9, but with the Möbius sum carried out in full, no split).* With $1_{\rm sqfree}(k) = \sum_{a^2 \mid k}\mu(a)$ and $T_D(X) = \sum_{b\ {\rm odd} \ge 1}\Phi(b/X)\chi_D(b)$ for $D = pp'$ ($\chi_D$ even, primitive, Gauss sum $\sqrt D$),
$$T_D(X) = \frac{X}{2\sqrt D}\Big[\sum_{\ell \ge 1}\chi_D(\ell)\hat\Phi(\ell X/D) - \frac{\chi_D(2)}{2}\sum_{\ell\ge1}\chi_D(\ell)\hat\Phi(\ell X/2D)\Big].$$
The square frequencies $\ell = j^2$ give $\sum_{j\ge1}F(j/J)$ with $F(y) = \hat\Phi(y^2)$ and $J = \sqrt{D/X} = a\sqrt{D/M}$, and by Poisson once more, exactly,
$$\sum_{j \ge 1}F(j/J) = \tfrac12 J\hat F(0) - \tfrac12F(0) + J\sum_{m \ge 1}\hat F(mJ).$$
The $\tfrac12J\hat F(0)$ terms carry $\sum_{a\ {\rm odd}}\mu(a)/a = 0$ and cancel; the rest, divided by $\mathrm{Den} = N\cdot\frac4{\pi^2}M\int\Phi$ and using $\hat\Phi(0) = 2\int_0^\infty\Phi$, gives
$$g - 1 = -\frac1N\sum_{p \ne p'}\frac{1}{\sqrt{pp'}}\Big[K\big(\sqrt{pp'/M}\big) + \Big(\frac{2}{pp'}\Big)\Big\{K\big(\sqrt{2pp'/M}\big) - \tfrac12K\big(\sqrt{pp'/2M}\big)\Big\}\Big] + (\text{non-square frequencies}),$$
$$K(J) = \frac{\pi^2}{8}\sum_{a\ {\rm odd\ sqfree}}\frac{\mu(a)}{a^2}K_1(aJ),\qquad K_1(J) = 1 - \frac{2J}{F(0)}\sum_{m\ge1}\hat F(mJ),\qquad F(y) = \hat\Phi(y^2).$$
*(Formula corrected 24 Dec 07:15 UTC, see 9m: the prefactor of the one-sided Poisson step is $X/\sqrt D$, the dual squares then give $-2K$ per pair and the odd-$b$ restriction returns $+K$ through the frequencies $2j^2$; the $(2/pp')$-weighted terms have mean zero over pairs and were mis-stated as $-\tfrac12(2/pp')K(\sqrt2J)$ in the first version. The tests of 9b–9i used the first version; the two differ by less than $0.02$ in kernel units at every tested point, `knots/kernel_corrected.log`.)* $K_1 \to 1$ for $J \to \infty$ (the Euler–Maclaurin regime of section 9, deficit $-1/\sqrt{pp'}$ per pair) and $K_1 \to 0$ for $J \to 0$ (a pair with $pp' \ll M$ contributes nothing). No constant is fitted: the input is the window $\Phi$ and the primes. The non-square frequencies are left out; their size is what the comparison measures.

*Against the exact enumeration (kernel $(1-g)N/W^2$; theory, exact, difference):*

| $P$ | $u = 1.2$ | 1.3 | 1.4 | 1.5 | 1.6 | 1.7 | 1.8 | 1.9 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|
| 397 | $.712/.620/+.092$ | $.596/.560/+.036$ | $.489/.478/+.011$ | $.370/.372/-.002$ | $.254/.256/-.002$ | $.122/.120/+.002$ | $.037/.038$ | $.015/.016$ | $.003/.003$ |
| 1997 | $.759/.719/+.040$ | $.669/.659/+.010$ | $.565/.564/+.001$ | $.454/.446/+.008$ | $.326/.321/+.005$ | $.196/.195/+.001$ | $.058/.058$ | $.017/.017$ | $.002/.003$ |
| 9973 | $.819/.779/+.040$ | $.743/.733/+.010$ | $.652/.644/+.008$ | $.542/.540/+.002$ | $.415/.414/+.001$ | | | | |

For $J = P^{1-u/2} \lesssim 10$ the closed form reproduces the exact kernel to $\pm 0.002$–$0.008$ (in $g$: $\pm 0.001$–$0.003$); the shortfall at $u \le 1.3$ ($J \ge 14$) grows toward small $u$ and is the non-square part (the small-moduli distribution of the primes, the Hooley–Montgomery–Soundararajan quantity), $+0.04$ at $u = 1.2$ for $P = 1997$ and $9973$, $+0.09$ at $P = 397$. Against the sampled measurements at $P = 10^5$ (se $0.055$): $-0.024, -0.036, -0.024$ at $u = 1.4, 1.5, 1.6$, within one se.

*Registered test (prediction committed in 889a7094 before the run): new window $\Phi(x) = x^6e^{-x^2/2}$, $P = 1997$, $u = 1.45, 1.55, 1.65, 1.75, 1.85$.* Predicted $g$: $0.8295, 0.8739, 0.9184, 0.9717, 0.9929$. Exact: $0.8303, 0.8753, 0.9176, 0.9713, 0.9926$. Largest difference $0.0014$: **PASS** (5/5, no fitted constant, new window, prediction first).

Status: the $u$-profile of the $\mathbb Z$-twin law is **derived** for $J \lesssim 10$ (i.e. $u \ge 2 - 2\ln 10/\ln P$): deficit $= W^2/N$ times a pair-average of the explicit kernel $K$, registered-tested. Open: the non-square part, which is the only remaining prime-specific ingredient beyond $W^2/N$ and which carries the drift with $P$ at fixed $J$. Reading against $\mathbb F_q[t]$: $K$ is the $\mathbb Z$ counterpart of the sharp step $(I_n - 1)/(q^n - 1)$ for $d < 2n$ (section 14); the smooth window spreads the step over $J \in [1, 7]$, and the non-square frequencies are the counterpart of the rational $q^{-3}$ corrections of FQ_QUADRATIC section 22.

*The remainder, frequency by frequency (`nonsquare.py`, `nonsquare.log`, `lhalf_model.py` output in `lhalf_model.log`; $P = 1997$; empirical).* For the $a = 1$ term the non-square frequencies contribute only $+0.0019$ to $g$ at $u = 1.2$ (the full shortfall is $0.014$), $+0.0019$ at $1.3$, $-0.0008$ at $1.4$, with no single dominant $\ell$ (largest $|C(\ell)|$ about $0.001$); the remainder is therefore carried by the $a \ge 3$ terms, i.e. it is a conditionally convergent Möbius sum $\sum_a \mu(a)a^{-1}\langle R\rangle_{a^2J^2}\cdot\tfrac12J\hat F(0)$ over the mean correlation $\langle R\rangle_X$ of the non-square frequencies $\ell \le X$, $R(\ell) = S_\ell^2 - \sum_{p \nmid \ell}1/p$, $S_\ell = \sum_p(\ell/p)p^{-1/2}$. The structure of $R$: $S_\ell$ is systematically negative, mean $-0.51$ (sd $0.37$) over the 71 non-square $\ell < 80$, so $\langle R\rangle \approx \bar S^2 + \mathrm{Var}(S) - \sigma = 0.26 + 0.14 - 0.73 = -0.33$: the Legendre matrix of the primes has *less* variance at small moduli than independent signs would give. The negativity is the prime-square term of the explicit formula (the mechanism of Chebyshev's bias): $\sum_{p \le P}\chi(p)p^{-1/2} \approx \ln L(\tfrac12,\chi) - \tfrac12\sum_{p \le P}1/p - \dots$; the model $S_\ell \approx \tfrac12[\ln L(\tfrac12,\chi_{D_1}) + \ln L(\tfrac12,\chi_{D_2})] - \tfrac12\sum 1/p - \tfrac13\sum\chi(p)p^{-3/2}$ ($D_{1,2}$ the discriminants of $\mathbb Q(\sqrt{\pm\ell_0})$, PARI `lfun`) has correlation $0.53$ with the exact $S_\ell$ and reproduces the sign and order of the mean ($-0.74$ vs $-0.51$; the rest is the finite-$P$ oscillation of the truncated prime sum). So the last open term of the law is the small-moduli variance deficit of the primes' Legendre matrix, the same quantity as the real-character prime-sum deficit of 23 Dec (memory: $1 - c(u)/\ln P$), now placed exactly inside the law: it enters through $\langle R\rangle_X$ weighted by $\mu(a)/a$, which explains both its growth toward small $u$ (larger $J$) and its slow decay with $P$ at fixed $J$ (more $a$-terms before the moduli become random-like). A closed form needs $\langle R\rangle_X$ as a function of $X/P$; open.

*Prior-art gate for 9b (web search, 24 Dec 02:30 UTC; two queries, extended mode).* No paper found with the combination Möbius over squarefree conductors + Poisson with the Gauss sum + second Poisson over the square frequencies for the second moment of $\sum_p(p/k)$ over a complete conductor family. Nearest: arXiv 2604.23661 (moments of Legendre-symbol sums over short intervals, prime modulus varying, "square products" and random multiplicative functions, zero-free assumption), Hussain–Lamzouri arXiv 2304.13025 (limiting distribution of Legendre paths), Klurman–Mangerel–Teräväinen arXiv 1909.12280 (variance of multiplicative functions in progressions, smooth moduli), Fiorilli–Martin arXiv 2008.05837 (Hooley's variance conjecture). The $W^2/N$ term itself is elementary (reciprocity + Poisson) and may well be in print under another name; the gate is "not found", not "new".

*Second registered test, new setting (prediction committed in e9d2bf3f, 02:33 UTC; exact run after): primes $p \equiv 3 \pmod 4$ (for these $(p/k) = (-1)^{(k-1)/2}(k/p)$, a sign that drops out of $S_k^2$, so the derivation predicts the same kernel with their own $W^2/N$ and $(2/p)$ signs), $P = 1999$, $N = 155$, window $x^4e^{-x^2/2}$.* Predicted $g$ at $u = 1.25, 1.35, 1.45, 1.55, 1.65, 1.75$: $0.7317, 0.7698, 0.8123, 0.8581, 0.9051, 0.9562$; exact: $0.7370, 0.7704, 0.8135, 0.8558, 0.9045, 0.9556$. Inside the derived range $J \le 10$ (five points) the largest difference is $0.0023$: **PASS**; the point at $J = 17.3$ ($u = 1.25$) is off by $+0.005$ in the direction and size of the non-square remainder seen for $p \equiv 1 \pmod 4$. The law is thus not specific to the class $1 \bmod 4$: within a class, the primes enter only through $W^2/N$, the $(2/p)$ signs and the distribution of $pp'/M$ (for mixed classes see 9f: there the deficit is arithmetic).

### 9c. The law in one sentence, and the two regimes of the remainder (`rprofile.py`, `rprofile2000.log`, `rprofile10000.log`; 24 Dec 02:37 UTC)

*Why the deficit exists.* Average the smoothed character sum $\sum_b\Phi(b/M)\chi_{pp'}(b)$ over the pairs: only the squares $b = j^2$ survive the average ($\chi_D(j^2) = 1$), giving $+\sum_j\Phi(j^2/M) \approx \tfrac12\sqrt M\int_0^\infty\Phi(x^2)\,dx$ per pair, a positive bias at the $\sqrt M$ scale. A squarefree conductor is never a square: the Möbius sum removes exactly these direct squares ($\sum_{a\ {\rm odd}}\mu(a)/a = 0$), and by Poisson duality what remains is the dual square term, $-\tfrac{2}{\pi^2}F(0)\,M/\sqrt{pp'}$ per pair, times the finite-$J$ kernel $K$. **The variance of the prime Legendre sums over squarefree conductors is below $N$ by $W^2/N$ because squarefree conductors cannot be squares, and Poisson duality charges them the dual squares for it.** The $\mathbb F_q[t]$ step $(I_n - 1)/(q^n - 1)$ is the same statement with a sharp degree window.

*The remainder has two regimes (empirical, both $P$).* With $R(\ell) = S_\ell^2 - \sigma_\ell$ and $\langle R\rangle_X$ its mean over non-square $\ell \le X$:

| regime | $\bar S_\ell$ | $\langle R\rangle$ | mechanism |
|---|---|---|---|
| $\ell \lesssim P$ | $\approx \tfrac12(\ln\ln\ell - \ln\ln P)$ to $\pm 0.1$ for $\ell \le 100$ (both $P$), then $\to 0^-$ | $-0.3$ to $-0.48$, flat from $\ell \approx 30$ to $\approx P$ | prime-square term of the explicit formula (Chebyshev bias) plus the symplectic Keating–Snaith mean $\tfrac12\ln\ln\ell$ of $\ln L(\tfrac12,\chi_\ell)$ |
| $P \ll \ell \ll P^2$ | $\to 0$ | $\approx -W^2/\sqrt X$ ($P = 1997$: $-0.16$ predicted vs $-0.13$ at $X = 10^5$; $-0.095$ vs $-0.075$ at $3\cdot10^5$) | $\sum_{\ell \le X}\chi_{pp'}(\ell) \approx 0$ once $X \gg \sqrt{pp'}$, so the non-squares pay for the squares: $\sum_{\ell\le X,\ {\rm ns}}R = -\sum_{j \le \sqrt X}R(j^2) \approx -W^2\sqrt X$ |
| $\ell \gg P^2$ | $0$ | $0$ | complete periods |

Numbers at $P = 9973$: $\langle R\rangle_X = -0.34, -0.39, -0.44, -0.44, -0.40, -0.33, -0.25, -0.17$ at $X = 10^2, 3\cdot10^2, 10^3, 3\cdot10^3, 10^4, 3\cdot10^4, 10^5, 4\cdot10^5$ (the sd of $S_\ell$ rises from $0.33$ at $\ell \sim 100$ to $0.80$ at $\ell \sim 3\cdot 10^5$ against $\sqrt{\sigma} = 0.91$: the Legendre matrix is still $22\,\%$ short of independent-sign variance at moduli $40P$). The remainder of the law is the Möbius sum $\propto J\hat F(0)\sum_a\mu(a)a^{-1}\langle R\rangle_{a^2J^2}$ over this profile; evaluated with the measured profile and the flat-regime approximation it gives a kernel shortfall of $0.025, 0.011, 0.005$ at $u = 1.2, 1.3, 1.4$ ($P = 1997$) against the observed $0.040, 0.010, 0.001$: right size and trend, not yet a formula (the $pp'$-spread of $J$ and the sign changes of $\hat\Phi$ are not in the estimate; the $a = 1$ term alone is only $13\,\%$). Open, and now well posed: a closed form for $\langle R\rangle_X$ in the first regime, i.e. for the mean and variance of $\sum_{p \le P}(\ell/p)p^{-1/2}$ over $\ell \le X < P$.

### 9d. The correlation profile derived (`cfunc.py`, `cfunc.log`; 24 Dec 02:50 UTC)

Write $T(X) = \sum_{p\ne p'}(pp')^{-1/2}\sum_{\ell\le X}\chi_{pp'}(\ell)$, so that $\langle R\rangle^{\rm ns}_X = [T(X) - \sqrt X(W^2 - \sigma)]/(X - \sqrt X)$ exactly. Pólya–Vinogradov for the even primitive $\chi_D$, $D = pp'$: $\sum_{\ell\le X}\chi_D(\ell) = \frac{\sqrt D}{\pi}\sum_{m\ge1}\chi_D(m)\frac{\sin(2\pi mX/D)}{m}$. Keeping the square frequencies $m = j^2$ (the non-squares average out over the pairs to first order, as in 9b):
$$\sum_{\ell \le X}\chi_D(\ell) \approx \sqrt X\,G(X/D),\qquad G(z) = \frac{1}{\pi\sqrt z}\sum_{j\ge1}\frac{\sin(2\pi j^2z)}{j^2},\qquad G(0) = 1,\quad G(z) = 1 - \sqrt z + O(z),\quad G(z)\to 0\ (z \gg 1),$$
hence $T(X) \approx \sqrt X\,W^2C(X)$ with $C(X) = W^{-2}\sum_{p\ne p'}(pp')^{-1/2}G(X/pp')$, and
$$\langle R\rangle^{\rm ns}_X \approx \frac{\sqrt X\,[W^2(C(X) - 1) + \sigma]}{X - \sqrt X}.$$
No fitted constant. Against the measured cumulative means (9c):

| $X$ | $10^3$ | $3\cdot10^3$ | $10^4$ | $3\cdot10^4$ | $10^5$ | $4\cdot10^5$ |
|---|---|---|---|---|---|---|
| $P = 1997$: predicted / measured | $-.401/-.362$ | $-.344/-.326$ | $-.266/-.254$ | $-.196/-.189$ | $-.132/-.128$ | $-.077/-.075$ |
| $P = 9973$: predicted / measured | $-.550/-.440$ | $-.492/-.438$ | $-.419/-.395$ | $-.346/-.329$ | $-.260/-.251$ | $-.177/-.172$ |

For $X \gtrsim P$ the profile is reproduced to $0.005$–$0.02$ at both $P$ (second regime **derived**: the non-squares pay for the squares, with the pair-by-pair completion function $G(X/pp')$; the approximate universality in $X/P^2$ of 9b is this $C$). For $X < P$ the prediction gives a plateau: since $1 - G(z) \approx \sqrt z$, $W^2(1 - C(X))/\sqrt X \to \sum_{p\ne p'}1/(pp') = \sigma^2 - \sum 1/p^2$, so the baseline of the first regime is the constant $-\sigma^2$ ($-0.46$ and $-0.61$ at the two $P$ after the $\sigma/\sqrt X$ term); the measured plateau is higher by $+0.15$ ($P = 1997$) and $+0.28$ ($P = 9973$) at $X = 100$, decaying to zero at $X \approx P$. This excess is the first-regime arithmetic: it has the size and shape of $\bar S_\ell^2$ (the Chebyshev–Keating–Snaith mean shift, $0.12$ and $0.18$ at $\ell \approx 100$) plus a part not yet named. Note the mechanism: the $-X/\sqrt D$ in $\sqrt X - X/\sqrt D$ is the Euler–Maclaurin boundary term $\tfrac12\cdot 2\pi z$ of the square frequencies in the Pólya–Vinogradov dual, i.e. the same $-\tfrac12F(0)$ mechanism that gives the main law. *The excess is the squared mean shift (`excess.py`, `excess2000.log`, `excess10000.log`, `excess5000.log`).* With $\Delta(X) = \langle R\rangle^{\rm meas}_X - \langle R\rangle^{\rm dual}_X$ and $\bar S_X$ the mean of $S_\ell$ over non-square $\ell \le X$:

| $X$ | 100 | 300 | 1000 | 3000 | $10^4$ |
|---|---|---|---|---|---|
| $P = 1997$: $\Delta$ / $\bar S_X^2$ | $.152/.237$ | $.099/.129$ | $.039/.057$ | $.018/.018$ | $.012/.005$ |
| $P = 4993$: $\Delta$ / $\bar S_X^2$ | $.211/.277$ | $.157/.171$ | $.068/.086$ | $.034/.039$ | $.020/.011$ |
| $P = 9973$: $\Delta$ / $\bar S_X^2$ | $.276/.304$ | $.206/.203$ | $.110/.113$ | $.053/.059$ | $.024/.018$ |

So $\langle R\rangle_X \approx \langle R\rangle^{\rm dual}_X + \bar S_X^2$ to about $0.03$ for $X \ge 100$ at three values of $P$: the dual squares fix the second moment of $S_\ell$ around zero, and the Chebyshev-bias mean shift adds its square. Equivalently $\mathrm{Var}_\ell(S_\ell) \approx \sigma + \langle R\rangle^{\rm dual}_X$, i.e. the *variance* of the prime sums around their mean is the dual-square quantity, with the plateau $\sigma - \sigma^2$ for $X \ll P$ (measured $\mathrm{Var} = 0.13, 0.12, 0.13$ at $X = 100$ for $P = 1997, 4993, 9973$ against $\sigma - \sigma^2 + \sigma/\sqrt X = 0.27, 0.25, 0.23$; the remaining gap is the $X \le 100$ roughness of the dual approximation, which at $X \ge 300$ is below $0.03$).

*Registered test (prediction `cfunc_P5000_predict.log` committed in 18ad079b at 02:51 UTC, measurement `rprofile5000.log` after): $P = 4993$, $X = 10^4, 3\cdot10^4, 10^5, 4\cdot10^5$.* Predicted $-0.360, -0.280, -0.202, -0.130$; measured $-0.340, -0.268, -0.196, -0.126$: differences $0.020, 0.012, 0.006, 0.004$, inside the stated $0.005$–$0.02$; with $\bar S_X^2$ added the residuals are $0.009, 0.008, 0.005, 0.004$. **PASS.**

Status: the correlation profile of the primes' Legendre matrix is derived in both regimes up to the mean shift $\bar S_X$, which is the classical Chebyshev-bias quantity ($\bar S_\ell \approx \tfrac12(\ln\ln\ell - \ln\ln P)$ for $\ell \le 100$); the remainder of the $\mathbb Z$-twin law is therefore the Möbius sum of 9c over a profile that is now explicit except for $\bar S$.

### 9e. Assembly of the remainder (partial), and the mean shift above $P$ derived (`assemble.py`, `assemble2000.log`; 03:25 UTC)

*Assembly.* Feeding the derived profile into the Möbius–Poisson sum with the excess spread over the pairs by their weight $(pp')^{-1/2}$ gives, at $P = 1997$, a kernel shortfall of $0.029, 0.023, 0.015$ (pointwise excess $E = R - R_{\rm dual}$) or $0.058, 0.042, 0.028$ ($E = \bar S^2$) at $u = 1.2, 1.3, 1.4$, against the observed $0.040, 0.010, 0.001$. Right order at $u = 1.2$, wrong trend in $u$: the observed remainder dies at $J \approx 10$ while the pair-averaged models decay slowly. So the remainder is **not** a functional of the pair-averaged profile $\langle R\rangle_X$; which pairs correlate with which frequencies matters (the exact Poisson code of section 9 keeps this and is right to $10^{-3}$). Negative result, recorded: a closed form of Rem needs the joint distribution of $(pp', \ell)$ in $\sum_{p \ne p'}(pp')^{-1/2}\chi_{pp'}(\ell)\hat\Phi(\ell M/a^2pp')$, not the marginal in $\ell$.

*The mean shift above $P$ is the removed squares.* For $\ell \gg P$ the single-prime sums $\sum_{\ell \le X}(\ell/p)$ run over complete periods and average to zero, so the mean of $S_\ell$ over the non-squares in $[a, b)$ is exactly the squares taken out: $\bar S_{[a,b)} = -W\,(\sqrt b - \sqrt a)/(b - a)$, i.e. $-W(\sqrt2 - 1)2^{1/4}/\sqrt{\ell} = -0.493\,W/\sqrt\ell$ for octave bins. Measured/predicted ratios with the exact bin formula: $P = 1997$: $0.97, 0.95, 0.97, 1.00$ (bins $2^{17}$–$2^{18}$, $2^{18}$–$4\cdot10^5$, $2^{15}$–$2^{16}$, $2^{13}$–$2^{14}$); $P = 4993$: $1.01, 0.99, 0.92$; $P = 9973$: $1.02, 1.00, 0.99, 1.04$: derived and checked at three $P$ for $\ell \gtrsim P$. Below $P$ the single-prime short sums equidistribute ($\sum_{\ell \le X}(\ell/p) \to \sqrt X$ on average over $p$, no counting bias), so the whole mean shift there is arithmetic: the Chebyshev–Keating–Snaith term, $\bar S \approx \tfrac12(\ln\ln\ell - \ln\ln P)$ for $\ell \le 100$ and smaller in size above (classical in mechanism, no closed form here). Summary of the Legendre-matrix statistics $S_\ell = \sum_{p\le P}(\ell/p)p^{-1/2}$ over non-square $\ell$: for $\ell \gtrsim 3P$ both the mean ($-0.493W/\sqrt\ell$) and the variance ($\sigma + \langle R\rangle^{\rm dual}$, 9d) are derived and checked at three $P$; for $\ell < P$ the variance is derived ($\sigma - \sigma^2$ baseline) and the mean is the Chebyshev bias.

### 9f. Mixed classes: a registered prediction that failed, and what the failure says (`zkernel_all_predict.log` → `zsq_exact2000_all.log`, `cross_exact.log`, `mixprofile.log`; 03:10–03:28 UTC)

*Prediction (committed b6a8c171 before the run).* With all odd primes, $S_k = \sum_p(p/k)$ (Jacobi), the pairs $p \not\equiv p' \pmod 4$ have $pp' \equiv 3 \pmod 4$; I predicted that these contribute no leading deficit, so $g - 1 \approx -(W_1^2 + W_3^2)/N \times$ kernel instead of $(W_1 + W_3)^2/N$: $g_{\rm pred} = 0.7559, 0.7955, 0.8373, 0.8827, 0.9300$ at $u = 1.3, \dots, 1.7$ ($P = 1999$, $N = 302$).

*Result.* Exact enumeration: $g = 0.7004, 0.7272, 0.7627, 0.8007, 0.8435$. **FAIL.** The split of $S_k^2 = A^2 + B^2 + 2AB$ (`cross_exact.py`) gives absolute deficits $N_c - \mathbb E[\cdot]/\mathbb E[N_k]\cdot N$: class 1: $34.7, 23.4, 10.1$; class 3: $38.4, 25.8, 11.2$; cross: $17.4, 22.4, 25.9$ at $u = 1.3, 1.5, 1.7$. The same-class deficits are the kernel law (they agree with the single-class runs); the cross term is a deficit of $0.15$–$0.22$ of $2W_1W_3 = 119.6$ that *grows* as $J$ falls, the opposite trend to $K$.

*Why the dual-square mechanism gives zero for mixed pairs.* For $D = pp' \equiv 3 \pmod 4$ the Jacobi symbol $(D/k)$ in odd $k$ is the even primitive Kronecker character of discriminant $4D$ (conductor $4D$, Gauss sum $2\sqrt D$), not an odd one (my first reason was wrong), but its dual square frequencies are only the odd $j^2$ ($\chi(2) = 0$), and $\sum_{j\ {\rm odd}}F(j/J) = \sum_jF(j/J) - \sum_jF(2j/J)$ has **no** $-\tfrac12F(0)$ term: the Euler–Maclaurin boundary cancels between all $j$ and even $j$. In the Pólya–Vinogradov form: $\sum_{j\ {\rm odd}}\sin(2\pi j^2z)/j^2 = \tfrac12\pi\sqrt z$ exactly to this order, with no $-\pi z$. So the leading dual-square deficit of a mixed pair is $0$, as first predicted; a post-hoc "half weight at $2J$" variant (`zkernel_all_corrected.log`) overshoots and has the wrong trend and is discarded. The observed cross deficit is therefore **arithmetic**: it comes from the non-square frequencies, i.e. from the correlations $A_\ell B_\ell$ of the two classes' prime sums $A_\ell = \sum_{p\equiv1}(p/\ell)p^{-1/2}$, $B_\ell = \sum_{p\equiv3}(p/\ell)p^{-1/2}$ (`mixprofile.log`: cumulative mean of $A_\ell B_\ell$ over odd non-square $\ell \le X$ is $+0.14, +0.11, +0.04, -0.02, -0.07, -0.10, -0.10, -0.08, -0.07$ at $X = 30$ to $2\cdot10^5$; sign change near $\ell \approx 500$, unlike $\langle R_1\rangle$ which is negative throughout), weighted by $\hat\Phi$, whose sign changes make the result depend on the joint structure (the lesson of 9e again).

*Consequences.* (i) The kernel law of 9b holds for pairs of the same class $\bmod 4$ (two registered passes); the sentence "the primes enter only through $W^2/N$" in 9b is too strong: it holds class by class. (ii) For mixed classes the whole deficit is arithmetic, growing toward $u = 2$, and the law for all primes together is $g - 1 = -(W_1^2 + W_3^2)/N\cdot\bar K - \mathrm{cross}$ with cross open. (iii) Lesson for the method: the registered test did its job; the fresh prediction at $P = 3989$ (`zkernel_all_fresh_predict.log`) is withdrawn, not run.

**The profile below $u = 1.4$ (24 Dec 2026, loops 7, 7b; `knots/zsq_measure_lowu.log`, `zsq_measure_lowu2.log`, $P = 49993$, $1 - W^2/N = 0.7385$).**

| $u$ | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.85 | 0.9 | 0.95 | 1.0 | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $g$ | 0.42 | 0.44 | 0.52 | 0.63 | 0.71 | 0.74 | 0.76 | 0.72 | 0.72 | 0.81 | 0.79 | 0.80 | 0.87 | 0.97 | 1.01 |
| $\Phi_{\rm eff} = (1-g)N/W^2$ | 2.2 | 2.1 | 1.8 | 1.4 | 1.1 | 1.0 | 0.9 | 1.1 | 1.1 | 0.7 | 0.8 | 0.8 | 0.5 | 0.1 | 0.0 |

Three regimes. (i) **Plateau, $0.8 \le u \le 1.4$:** $g = 1 - W^2/N$ with $\Phi = 1$, the full Euler–Maclaurin boundary term, exactly as the derivation says for $u$ well below $2$; the seven points lie within $1.5$ se of $0.7385$ (mean $0.762$). (ii) **Poisson decay, $1.4 < u \le 2$:** $\Phi(u) \to 0$, derived and registered (three tests). (iii) **Zeros regime, $u < 0.75$:** an extra deficit beyond $W^2/N$ growing as $u$ decreases. A registered guess $g = u - c/\ln P$ (slope from the mean zero density) failed at $u \le 0.5$: there the conductors are a few dozen specific small $k$ and $S_k$ is governed by the actual low zeros of $L(s, \chi_k)$ and $L(s, \chi_k\chi_{-4})$ through the explicit formula, not by the mean density. Status: (i) and (ii) derived; (iii) classical in principle (explicit formula), to be checked per conductor.

**Regime (iii) is the explicit formula (24 Dec, `knots/zeros_check2.py`, `zeros_check2.log`).** For the conductors $k = 5, 13, 17, 29, 37$ the smoothed prime-power sum $A(k) = \tfrac12[\psi_w(\chi_k) + \psi_w(\chi_k\chi_{-4})]$ with $w(n) = 1 - \ln n/\ln P$, $P = 49993$, was compared with the zero sum $B(k) = -\tfrac12\sum_\rho J(\rho)$, $J(\rho) = -1/\rho + (P^\rho - 1)/(\rho^2 \ln P)$, over the zeros of both $L$-functions with $|\gamma| \le 40$ (found as sign changes of the completed real $Z$-function, 16–38 zeros each). Results $A - B = -2.6, -2.2, -2.1, -1.8, -1.6$ at scale $\sqrt P = 224$: the difference is the omitted constant of the explicit formula (trivial zeros and the $s = 0$ term), slowly varying in $k$. So for $u < 0.75$, where the window holds a few dozen specific small conductors, $S_k$ is the sum over the actual low zeros of two $L$-functions; the family variance is then a sum over zero pairs, not a density statement, which is why the registered $g = u - c/\ln P$ failed. Classical; recorded to close the regime. (The first attempt with the sharp cutoff at $P$ and $T = 60$ was useless: for $k = 5$ it predicted $-8$ against $-36$, the zero sum converging too slowly.)


### 9g. Audit of the 9b constants (loop 29, 03:30–06:45 UTC; `knots/factor2_check.log`, `factor2_split.py`, `factor2_split.log`, `cross_exact_hi.log`)

**Mixed-pair prediction at $u \ge 1.8$ (registered in `mixk_predict.log`, commit 9c0e4e7d) failed in scale, passed in shape.** Finite-$J$ mixed kernel $k_1(J) = -\frac{2}{F(0)}\cdot 2J\big[\sum_m\hat F(2mJ) - \tfrac12\sum_m\hat F(mJ)\big]$, Möbius-summed, predicted the cross deficit $N - E[2AB]$ (absolute, $P = 1999$) as $13.4, 8.3, 2.3, 0.7$ at $u = 1.8, 1.9, 2.0, 2.1$; the exact enumeration gave $26.9, 16.7, 4.6, 1.4$. Ratio observed/predicted $= 2.0, 2.0, 2.0, 2.0$. The turnover and the decay are right; the scale is off by exactly $2$. *(empirical; registered)*

**Where the factor 2 sits: an exact audit of the one-sided Poisson step.** For the single-pair sum $T_D(X) = \sum_{b\ {\rm odd}\ge1}\Phi(b/X)\chi_D(b)$ the written formula (9b, prefactor $X/(2\sqrt D)$) is off by $2$: computed directly for $D = 1009\cdot1013$, $1019\cdot1031$ (same class) and $1009\cdot1019$ (mixed), $X = 2\cdot10^4$, the direct sum equals the bracket with prefactor $X/\sqrt D$ ($-113.73$ vs $-56.87$, $+262.52$ vs $+131.26$, $+130.17$ vs $+65.08$; `pair_poisson_check.log`). At $P = 97$ ($N = 11$, $u = 1.4$) the full chain "exact enumeration over squarefree $k$" $= -0.13151$, "per-pair direct Möbius sum" $= -0.13151$, "per-pair dual with $X/\sqrt D$" $= -0.13151$, "per-pair dual with $X/(2\sqrt D)$" $= -0.06576$ (`factor2_check.log`). So the one-sided sum over odd $b$ dualises with $X/\sqrt D$, and line 172 of 9b must read $X/\sqrt D$. *(computed)*

**The coded kernel is nevertheless the right total, for a reason the text does not give.** Splitting the exact dual sum (with $X/\sqrt D$) into the frequencies $\ell = j^2$ of the first bracket and everything else (`factor2_split.log`):

| $P$ | $u$ | $J_{\rm typ}$ | squares $\ell = j^2$ | all other $\ell$ | total | coded kernel (`predict`) |
|---|---|---|---|---|---|---|
| 97 | 1.4 | 3.9 | $-0.852$ | $+0.483$ | $-0.369$ | $-0.455$ |
| 97 | 1.6 | 2.5 | $-0.413$ | $+0.176$ | $-0.238$ | $-0.208$ |
| 149 | 1.4 | 4.5 | $-0.894$ | $+0.496$ | $-0.399$ | $-0.469$ |
| 149 | 1.6 | 2.7 | $-0.386$ | $+0.189$ | $-0.197$ | $-0.199$ |

(units $W^2/N$). The square frequencies alone are exactly $2\times$ the coded kernel; the rest gives back about half of it; the total agrees with the coded kernel to $0.03$–$0.09$ at $N = 11$–$16$ and to $10^{-3}$ at $N \ge 150$ (the three registered tests of 9b–9d). **Caveat on the split:** the column "all other $\ell$" contains the frequencies $\ell = 2j^2$ and the squares of the second ($2D$) bracket, which the kernel counts as its $-\tfrac12(2/pp')K(\sqrt2 J)$ term, so this split does not isolate the kernel's own remainder. What is established: (a) the prefactor in 9b is $X/\sqrt D$; (b) with that prefactor the "squares only" mechanism predicts twice the measured deficit, and the measured deficit is reproduced by the written kernel only because another frequency class pays back half; (c) the mixed-class kernel of `mixk.py`, which was built on the written (halved) prefactor, is off by exactly the same factor $2$ in the other direction, i.e. with $X/\sqrt D$ it is **right at all four registered points** ($26.8, 16.6, 4.5, 1.3$ vs $26.9, 16.7, 4.6, 1.4$). *(computed; the identification of the paying class is open)*

**Consequence for the one-sentence law.** The sentence of 9c survives as a mechanism but its bookkeeping changes: the dual squares charge $2\times W^2/N\cdot K$, and a second class (to be identified; the candidates are $\ell = 2j^2$ with the character value $(2/pp')$ averaged over pairs, and the squares of the $2D$-bracket) refunds half. The identification is one bounded computation (redo the split with the kernel's three classes: $j^2$ in bracket 1, $j^2$ in bracket 2, rest) and is the first item of the next session. Until it is done, 9b–9d stand as *verified formula with an incomplete derivation*, and the mixed-class result of 9f is reversed: the mixed pairs do follow a dual-square kernel, with the prefactor $X/\sqrt D$ and only the odd dual squares.

**Registered test of the corrected mixed kernel at a fresh $P$ (loop 30, 06:42 UTC; `knots/mixk2.py`, `mixk2_predict_P1500.log` committed as eb4bb48e before `cross_exact2.py` → `cross_exact_P1500.log`).** Prediction $\Delta_{\rm cross} = \sum_{\rm mixed\ pairs}(pp')^{-1/2}K_{\rm mix}(\sqrt{pp'/M})$ with the prefactor $X/\sqrt D$ (twice the 9f value), $P = 1499$ ($N = 238$, $2W_1W_3 = 97.08$):

| $u$ | 1.5 | 1.7 | 1.9 |
|---|---|---|---|
| predicted | 19.08 | 21.24 | 13.37 |
| exact | 19.1 | 21.5 | 13.5 |

Differences $0.0, 0.3, 0.1$ in absolute units (relative to $2W_1W_3$: $0.000, 0.003, 0.001$). With the four post-hoc points of 9g this makes seven points at two values of $P$. **The dual-square kernel now covers all odd primes:** same-class pairs ($pp' \equiv 1 \bmod 4$, conductor $pp'$, all dual squares, plus the $(2/pp')$ term) and mixed pairs ($pp' \equiv 3 \bmod 4$, conductor $4pp'$, odd dual squares only, no $2$-term), both with prefactor $X/\sqrt D$. The 9f conclusion "the cross deficit is arithmetic" is withdrawn: it was the factor-2 slip. *(derived up to the open bookkeeping of 9g; registered pass at a fresh $P$)*

**Full variance, all odd primes, registered at a fresh $P$ (loop 31, 06:44 UTC; `knots/predict_all.py`, `predict_all_P3000.log`, `mixk2_predict_P3000.log` committed as 290561bd before `cross_exact_P3000.log`).** All three deficits of $N - E[S_k^2]/E[N_k]$ with $S_k = A_k + B_k$ (primes $\equiv 1$, resp. $3 \bmod 4$, all $p \le 2999$, $N = 429$) predicted from the kernels with no fitted constant (same-class kernel $K$ of 9b for $A^2$ and $B^2$, mixed kernel of fact 2105 for $2AB$), absolute units:

| $u$ | $A^2$ pred | exact | $B^2$ pred | exact | $2AB$ pred | exact |
|---|---|---|---|---|---|---|
| 1.5 | 34.76 | 34.5 | 36.27 | 36.5 | 29.00 | 28.9 |
| 1.7 | 15.92 | 15.7 | 16.29 | 16.5 | 33.97 | 34.2 |
| 1.9 | 1.35 | 1.2 | 1.35 | 1.5 | 23.54 | 23.7 |

Nine of nine within $0.3$ absolute ($< 10^{-3}$ of $N$). Small known imperfection: `predict_all.py` takes $P$ as the largest prime of each class ($2969$ for the class $1$), while the enumeration uses $M = 2999^u$; the shift in $J$ is $0.5\,\%$ and is below the differences shown. **Reading.** The variance of the prime Legendre sum over all odd squarefree conductors, for every $u$ in $[1.3, 2.1]$ tested, is $N$ minus a sum over prime pairs of $(pp')^{-1/2}$ times one of two explicit kernels of $\sqrt{pp'/M}$, both from the dual squares of the conductor. With the plateau (9b), the profile (9d), the removed-square mean (9e) and now the mixed pairs, the second moment of this matrix is fully predicted; what remains open is the bookkeeping of 9g (which frequency class refunds half) and the higher moments.

### 9h. Fourth cumulant: a registered prediction that failed, and the Gaussian law it leaves (loop 32, 06:50–06:52 UTC; `knots/kurt_pred.py`, `kurt_pred_P3000.log` committed as 281043de before `kurt_exact.py` → `kurt_exact_P3000.log`)

*Prediction.* Apply the dual-square mechanism to quadruple products: $E_k[(pqrs/k)] = -(pqrs)^{-1/2}[K(J) - \tfrac12(2/pqrs)K(\sqrt2J)]$, $J = \sqrt{pqrs/M}$, giving $\kappa_4 = -2N + 12\Delta_2 - 3\Delta_2^2 - \Delta_4$ with $\Delta_4 = 24\sum_{\rm 4-sets}$ of that term ($\approx 5033$ at $P = 2969$, $N = 211$, primes $\equiv 1 \bmod 4$). Predicted $\kappa_4 = -14242, -10412, -7114$ at $u = 1.2, 1.4, 1.6$.

*Exact.* $m_2 = 156.36, 168.91, 184.58$ ($\Delta_2 = 53.93, 41.38, 25.71$; kernel: $56.16, 42.71, 25.64$, the 9b check again), $\kappa_4 = -332, +145, -191$, i.e. $\kappa_4/m_2^2 = -0.014, +0.005, -0.006$. **Failed by two orders of magnitude.** *(registered; empirical)*

*What the failure says (derived afterwards, heuristic).* The missing piece is $+3\Delta_2^2 + \Delta_4 - O(N)$: the distinct-quadruple sum is $+8166$ at $u = 1.2$ against $3\Delta_2^2 = 8725$. By reciprocity $\sum_{p,q,r,s}(pqrs)^{-1/2}\chi_{pqrs}(\ell) = (\sum_p(\ell/p)p^{-1/2})^4 + \dots$, so in the dual the non-square frequencies of a quadruple character carry the Wick pairings $E[(pq/k)]\,E[(rs/k)]$ of the pair means; they are not a remainder but the whole Gaussian structure. **The dual squares shift the mean of each pair character $(pq/k)$ by $-(pq)^{-1/2}K$; everything else is Wick.** Consequence: $S_k$ over odd squarefree conductors is Gaussian with variance $m_2 = \sum_p a_p - \Delta_2$, $\Delta_2$ from the kernel, to within $|\kappa_4|/m_2^2 < 0.015$ at $N = 211$; the residual $\kappa_4 + 2N - 12\Delta_2 = -557, +70, -77$ is of the size of the Rademacher term and not resolved. This is the statement needed for tail counts (9i).

### 9i. First predictive use: tail counts of the prime Legendre sum (loop 33, 06:53 UTC; `knots/tail_pred.py`, `tail_pred_P2500.log` committed as 4840c037 before `tail_exact.py` → `tail_exact_P2500.log`)

*Law (9b + 9h).* Over odd squarefree conductors $k$ with weight $\Phi(k/M)$, $S_k = \sum_{p \equiv 1 (4),\ p \le P}(p/k)$ is Gaussian with variance $\sigma^2 = \sum_p a_p - \Delta_2$, $a_p = 1 - 1/(p+1)$, $\Delta_2 = \sum_{p \ne p'}(pp')^{-1/2}[K(J) - \tfrac12(2/pp')K(\sqrt2J)]$. No fitted constant. Registered at a fresh $P = 2477$ ($N = 180$):

| | $u = 1.3$ pred | exact | $u = 1.5$ pred | exact |
|---|---|---|---|---|
| $\sigma^2$ | 136.58 | 137.40 | 149.84 | 150.16 |
| $E\lvert S_k\rvert$ | 9.325 | 9.352 | 9.767 | 9.798 |
| weight with $\lvert S_k\rvert > 2\sigma$ | 0.0455 | 0.0459 | 0.0455 | 0.0434 |
| $> 2.5\sigma$ | 0.0124 | 0.0125 | 0.0124 | 0.0122 |
| $> 3\sigma$ | 0.0027 | 0.0026 | 0.0027 | 0.0029 |
| $> 1\sigma$ | 0.317 | 0.334 | 0.317 | 0.304 |

Variance to $0.6\,\%$ and $0.2\,\%$, mean absolute value to $0.3\,\%$, the $2\sigma$–$3\sigma$ tails to $1$–$7\,\%$ (the $1\sigma$ row shows the lattice: $S_k$ is an integer with $S_k \equiv N_k \pmod 2$, so a threshold near $11.7$ falls between two allowed values and the exact fraction jumps). **This is the first quantity about the primes we predict rather than describe: how many conductors below a given size carry a prime Legendre sum beyond a given threshold, from the window and the primes alone.** *(derived up to the 9g bookkeeping; registered pass at a fresh $P$)*

### 9j. Prior art found for the mechanism of 9b (gate rerun, 24 Dec 06:55 UTC; arXiv 0806.4830, arXiv 1208.5962)

The gate of 9b searched the moments/variance literature and missed the Katz–Sarnak literature. Peng Gao, *n-level density of the low-lying zeros of quadratic Dirichlet L-functions* (arXiv 0806.4830, 2008; family $\chi_{8d}$, $d$ odd squarefree, smooth weight $\Phi(d/X)$) contains the mechanism of 9b in full: $\mu^2(d) = \sum_{l^2 \mid d}\mu(l)$ (his §2.1), Poisson summation over $d$ when the prime product $P \ne \square$ and $X < P$ ("Our idea then is to apply the Poisson summation formula", §2.1), and the dual sum restricted to the square frequencies, which in his §3 reads (from the PDF, formula after (3.11))
$$\sum_{\alpha \le Z}\frac{\mu(\alpha)}{\alpha^2}\sum_{m \ge 1}(-1)^m\tilde\Phi\Big(\frac{m^2X}{2\alpha^2\prod p_i}\Big),$$
evaluated in the limit by his Lemma 3.5, $\sum_m(-1)^m\tilde\Phi(m^2/y^2) = -\hat\Phi(0)/2 + O(U/y)$: that is the Euler–Maclaurin boundary term of section 9 ("each pair contributes $-1/\sqrt{pp'}$"). Entin–Roditty-Gershon–Rudnick (arXiv 1208.5962, 2013) compute the same square contribution in the hyperelliptic ensemble over $\mathbb F_q[t]$ and show it matches Gao's term: that is the $\mathbb F_q[t]$ twin $(I_n-1)/(q^n-1)$ of section 9 in its structure.

**What is Gao's and what is ours, after the gate.** Gao's: the Möbius–Poisson–dual-squares mechanism, its limit value, and the Katz–Sarnak reading (the off-diagonal term of the $n$-level density for Fourier support in $(1,2)$). Ours (not found): (i) the finite-conductor kernel $K(J)$, i.e. the second Poisson summation over $m$ that turns his square sum into $K_1(J) = 1 - \frac{2J}{F(0)}\sum_m\hat F(mJ)$ with $J = \alpha\sqrt{pp'/M}$, and its Möbius sum $K$; he keeps only $-\hat\Phi(0)/2 + O(U/y)$; (ii) the odd-$k$ family with the $(2/pp')$ term and the mixed-class kernel of fact 2105 (his family has $8d$, so no mixed classes); (iii) the exact finite-conductor confirmations to $10^{-3}$ at $N$ up to $429$ (he works under GRH with error terms, we count); (iv) the correlation profile of 9d (regime $X \gtrsim P$) and the removed-square mean of 9e; (v) the Gaussian tail law of 9i and the failed quadruple prediction of 9h (his $n$-level results for support $< 2$ are the zero-side statement of the same Gaussianity). **Relabel:** the "one sentence" of 9c is Gao's mechanism in words; 9b–9d are "a finite-conductor kernel for Gao's off-diagonal term, verified by exact enumeration". Gate status for $K(J)$: not found (two papers read in full; the IMRN version and Gao's thesis not checked). *Lesson for FINDINGS: a gate on a variance statement must also search the n-level-density literature of the same family.*

### 9k. The finite-conductor kernel as a conditional proposition on Gao's lemmas (loop 35, 07:00 UTC)

**Proposition (conditional on GRH; proof skeleton on Gao, arXiv 0806.4830).** Let $\Phi$ be smooth with $\Phi(x) = x^4e^{-x^2/2}$ (or any Schwartz window vanishing at $0$), $M = P^u$ with $1 < u < 2$, $\mathcal P$ the primes $p \equiv 1 \pmod 4$, $p \le P$, $N = |\mathcal P|$, and for odd squarefree $k$ let $S_k = \sum_{p \in \mathcal P}(p/k)$. Then
$$\frac{\sum_k\mu^2(k)\,\Phi(k/M)\,S_k^2}{\sum_k\mu^2(k)\,\Phi(k/M)} = \sum_{p}\Big(1 - \frac1{p+1}\Big) - \sum_{p \ne p'}\frac{1}{\sqrt{pp'}}\Big[K\big(\sqrt{pp'/M}\big) - \tfrac12\Big(\frac{2}{pp'}\Big)K\big(\sqrt{2pp'/M}\big)\Big] + E,$$
with $K$ as in 9b and $E \ll_\varepsilon N^2 M^{-1/2+\varepsilon} + N\,M^{-1}P^{1+\varepsilon}$ (the sum over $k$ odd).

*Proof skeleton; each step names its source.*
1. **Diagonal.** $p = p'$: $\sum_k\mu^2(k)\Phi(k/M)1_{p \nmid k} / \sum_k\mu^2(k)\Phi(k/M) = 1 - 1/(p+1) + O(M^{-1/2+\varepsilon})$: the density of odd squarefree $k$ divisible by $p$ among odd squarefree $k$ is $1/(p+1)$ (elementary; the error is the squarefree counting error with a smooth weight). *(proved)*
2. **Möbius and Poisson.** For $p \ne p'$, $D = pp' \equiv 1 \pmod 4$, write $\mu^2(k) = \sum_{a^2 \mid k}\mu(a)$ and $k = a^2b$. For $(a, 2D) = 1$ the inner sum $\sum_{b\ {\rm odd}}(D/b)\Phi(a^2b/M)$ is Gao's (2.10)-type short character sum ($\chi_D$ even, primitive of conductor $D$, $M/a^2 < D$ in the range that matters); his §2.1 Poisson formula (our 9g-audited form, prefactor $X/\sqrt D$ with $X = M/a^2$) gives the dual sum $\sum_\ell\chi_D(\ell)\hat\Phi(\ell X/D)$ with the even-$\ell$ correction $-\tfrac12\chi_D(2)\sum_\ell\chi_D(\ell)\hat\Phi(\ell X/2D)$. The tail $a > A$ of the Möbius sum is $\ll N^2 M/A$ trivially; take $A = M^{1/2}$. *(Gao §2.1, Lemma 3.2; our 9g check at $D \approx 10^6$)*
3. **Square frequencies.** $\ell = j^2$, $(j, D) = 1$: $\chi_D(j^2) = 1$ and the sum is $\sum_{j \ge 1}F(j/J)$ with $F(y) = \hat\Phi(y^2)$, $J = a\sqrt{D/M}$. Gao evaluates this as $-\tfrac12F(0) + O(U/J)$ (his Lemma 3.5, limit form). **Our step:** Poisson once more in $j$, exactly, $\sum_{j\ge1}F(j/J) = \tfrac12J\hat F(0) - \tfrac12F(0) + J\sum_{m\ge1}\hat F(mJ)$; the $J\hat F(0)$ terms cancel over $a$ by $\sum_{a\ {\rm odd}}\mu(a)/a = 0$ (absolutely convergent after the smooth weight, since the $a$-sum is cut at $A$ and $\sum_{a \le A,\ {\rm odd}}\mu(a)/a \ll \exp(-c\sqrt{\log A})$), leaving $-\tfrac12F(0)K_1(J)$ with $K_1(J) = 1 - \frac{2J}{F(0)}\sum_{m\ge1}\hat F(mJ)$; the Möbius sum over $a$ gives $K$. The condition $(j, D) = 1$ removes $j \equiv 0 \pmod p$ or $p'$, a relative $O(1/p + 1/p')$ correction, absorbed in $E$ after summing over pairs ($\ll N\sum_p 1/p \cdot W^2/N$). *(proved as an identity; the error bookkeeping is ours)*
4. **Non-square frequencies.** $\ell \ne \square$: by reciprocity $\sum_{p \ne p'}(pp')^{-1/2}\chi_{pp'}(\ell) = \big(\sum_p(\ell/p)p^{-1/2}\big)^2 - \sum_p 1/p$ up to the $(\ell, pp') > 1$ terms, so the non-square part is $\sum_{\ell \ne \square}\hat\Phi(\ell X/D)\,[S_\ell^2 - \sigma_\ell]$ averaged with the $a$-weights: a sum of prime sums of the *individual* characters $\chi_\ell$. Under GRH each $\sum_{p \le P}(\ell/p)p^{-1/2}\ll \log^2(\ell P)$ (Gao's Proposition 3.1 with $n = 1$, his bound $E(U;\chi,\hat g) \ll \log^3(qX)$ in the smooth form), hence this part is $\ll N\,M^{-1}P^{1+\varepsilon}$ after summing over $\ell \ll D/X$ frequencies with $\hat\Phi$ decay and over pairs. This is the step that is conditional and that 9d measures directly (the profile $\langle R\rangle_X$). *(Gao Prop. 3.1 under GRH; empirical in 9d)*
5. **Normalisation.** Divide by $\sum_k\mu^2(k)\Phi(k/M) = \frac{4}{\pi^2}M\int_0^\infty\Phi\,(1 + O(M^{-1/2}))$; $\hat\Phi(0) = 2\int_0^\infty\Phi$ and $\sum_{a\ {\rm odd}}\mu(a)/a^2 = 8/\pi^2$ give the stated coefficients. *(proved)*

*Status.* Steps 1, 3, 5 are exact or elementary; step 2 is Gao's Poisson step, audited exactly in 9g; step 4 is Gao's GRH bound applied to our weight (not re-derived line by line; the shape of $E$ is what his bounds give, the constants are not tracked). The proposition is therefore *conditional on GRH and on carrying Gao's error terms through our weight*, which I have not done in full. The exact enumerations (9b–9d, 9g, 9i: $N$ up to $429$, agreement to $10^{-3}$) are consistent with $E$ of the stated size. **What is new relative to Gao:** the exact finite-$J$ kernel in step 3 (he stops at the limit), and the resulting statement at finite conductor, which is what makes the tail counts of 9i computable. *(derived; conditional)*

*Registered consequence to test next (not yet run):* the $O(1/p + 1/p')$ correction of step 3 predicts the small systematic excess of the exact over the kernel seen in 9h ($\Delta_2$ exact $53.93$ vs kernel $56.16$ at $u = 1.2$, i.e. the kernel over-predicts by $4\,\%$ at $u = 1.2$ and by $0.3\,\%$ at $u = 1.6$): with the $(j, D) = 1$ condition the pair term is multiplied by $(1 - 1/p)(1 - 1/p')$-type factors whose average over pairs is $1 - 2\sum_p p^{-3/2}/W$; at $P = 2969$ this is $\approx 1 - 0.03$. The sign and size match; the $u$-dependence (the correction should not depend on $u$) does not, so the $u = 1.2$ excess has another source (the regime (iii) of 9b, $J$ small for the smallest pairs). Left as the first check of the next session.

### 9l. The $p^{-1/2}$-weighted sum (the $\log L$ proxy): registered at $P = 2477$ (loop 36, 07:02 UTC; `knots/wvar_pred.py`, `wvar_pred_P2500.log` committed as d5fca43b before `wvar_exact.py` → `wvar_exact_P2500.log`)

$T_k = \sum_{p \equiv 1 (4),\ p \le P}(p/k)\,p^{-1/2}$, the prime part of $\tfrac12[\log L(\tfrac12,\chi_k) + \log L(\tfrac12,\chi_{-4k})]$ truncated at $P$. Prediction: $E_w[T_k^2] = \sum_p a_p/p - \sum_{p\ne p'}(pp')^{-1}[K(J) - \tfrac12(2/pp')K(\sqrt2J)]$, diagonal $0.69798$.

| $u$ | conductors | predicted | exact | rel. diff |
|---|---|---|---|---|
| 0.8 | 1579 | 0.3528 | 0.3006 | $-15\,\%$ (zeros regime of 9b (iii); $E[T_k] = -0.091$) |
| 1.0 | 7530 | 0.4633 | 0.4688 | $+1.2\,\%$ |
| 1.2 | 35935 | 0.5741 | 0.5712 | $-0.5\,\%$ |
| 1.4 | 171511 | 0.6404 | 0.6388 | $-0.2\,\%$ |

Three of four pass; the failure at $u = 0.8$ is the known boundary (conductors below $P$, individual low zeros). The pair term is large here: at $u = 1$ it removes a third of the diagonal ($0.235$ of $0.698$), so this is not a small correction but the main structure of the variance of the $\log L$ proxy over squarefree conductors. *(registered; derived up to 9g/9k)*


### 9m. The 9g bookkeeping closed: which frequencies refund half (loop 37, 07:14 UTC; `knots/factor2_classes.py`, `factor2_classes.log`, `kernel_corrected.py`, `kernel_corrected.log`)

Exact four-class split of the dual sum (prefactor $X/\sqrt D$, verified in 9g) at $P = 149$, units $W^2/N$:

| $u$ | A: $\ell = j^2$ in bracket 1 | B: $\ell = j^2$ in bracket 2 | C: $\ell = 2j^2$ (both brackets) | D: rest | total |
|---|---|---|---|---|---|
| 1.4 | $-0.859$ | $-0.035$ | $+0.461$ | $+0.035$ | $-0.399$ |
| 1.6 | $-0.370$ | $-0.016$ | $+0.192$ | $-0.003$ | $-0.197$ |

C is $-A/2$ to $4\,\%$ and $D \approx 0$. *Reason (proved, one line):* the odd-$b$ restriction is $\sum_{b\ {\rm odd}} = \sum_b - \sum_{b\ {\rm even}}$, and the dual of the even-$b$ sum (bracket 2, weight $-\tfrac12\chi_D(2)$, argument $\ell X/2D$) contains the frequencies $\ell = 2j^2$ with character value $\chi_D(2j^2) = \chi_D(2)$, so its systematic part is $-\tfrac12\chi_D(2)^2\sum_j\hat\Phi(j^2X/D) = -\tfrac12 A$: exactly half of the dual squares of bracket 1, with the opposite sign, for every pair. The $(2/pp')$-weighted classes (B, and the bracket-1 part of C) have mean zero over pairs. **Corrected pair term:** $-\frac1N(pp')^{-1/2}\big[K(J) + (2/pp')\{K(\sqrt2J) - \tfrac12K(J/\sqrt2)\}\big]$, systematic part $K(J)$ alone. Against the stored exact enumerations ($P = 397, 1997, 9973$; `kernel_corrected.log`) the corrected and the first formula differ by at most $0.02$ in kernel units and both agree with the exact values for $u \ge 1.4$ (differences $\le 0.016$); for $u \le 1.3$ both over-predict (the zeros regime (iii) of 9b, $+0.04$ at $u = 1.2$ for all three $P$: a $P$-independent excess, the next derivation target). **The derivation of 9b is now complete and consistent with its normalisation: dual squares $-2K$, odd-$b$ refund $+K$, net $-K$ per pair.** This also closes step 3 of the proposition in 9k (replace "$-\tfrac12F(0)K_1$" by "$-F(0)K_1$ from the squares and $+\tfrac12F(0)K_1$ from the even-$b$ correction"). *(computed and proved for the systematic part)*

*Bridge to the $L$-values (exploratory, `knots/lbridge.py`, `lbridge_P2500_u1.log`).* Over $3009$ odd squarefree $k$ at $u = 1$ ($P = 2477$), the correlation between $T_k$ and $\Lambda_k = \tfrac12[\log|L(\tfrac12,\chi_D)| + \log|L(\tfrac12,\chi_{-4D})|]$ (PARI `lfun`, $D = \pm k \equiv 1 \bmod 4$) is $0.64$, regression slope $0.58$, $\mathrm{Var}\,\Lambda_k = 0.386$ against $\mathrm{Var}\,T_k = 0.465$. The kernel variance of 9l is therefore the main term of the variance of $\log L$ at the central point over squarefree conductors; the full prediction (prime powers, the smooth cutoff at $\sqrt{|D|}$ of the approximate functional equation, both $L$-functions) is the next registered target.

### 9n. The kernel against the second moment of $L(\tfrac12,\chi_k)$: 20 % of the off-diagonal, not all of it (loop 38, 07:20–07:26 UTC; `knots/lmom_exact.py`, `lmom_diag.py`, `lmom_offdiag.py` and logs; exploratory, the exact value was computed before the prediction)

Family: odd squarefree $k \equiv 1 \pmod 4$ (even primitive characters), weight $\Phi(k/M)$, $M = 10^4$, $15193$ conductors, $L(\tfrac12,\chi_k)$ by PARI `lfun`. Approximate functional equations checked against PARI on three conductors ($L$ to $10^{-6}$, $L^2$ to $5\cdot10^{-5}$): $L(\tfrac12) = 2\sum_n\chi(n)n^{-1/2}\,\Gamma(\tfrac14,\pi n^2/q)/\Gamma(\tfrac14)$ and $L(\tfrac12)^2 = 2\sum_n d(n)\chi(n)n^{-1/2}V_2(\pi n/q)$ with $V_2$ the Mellin inverse of $[\Gamma(\tfrac14+s/2)/\Gamma(\tfrac14)]^2/s$.

| | exact | diagonal ($n = \square$, exact over the family) | off-diagonal |
|---|---|---|---|
| $E[L]$ | 3.36794 | 3.37821 | $-0.0103$ |
| $E[L^2]$ | 19.26625 | 20.50135 | $-1.2351$ |

*Kernel prediction of the off-diagonal of $E[L^2]$* (single-character dual-square term $E_k[\chi_{s^\ast}(k)\Phi_n(k)]$ with $f_c = \tfrac14$ for odd and $\tfrac12$ for even conductors, the $J\hat F(0)$ term cancelled analytically, $a \le 61$, $s \le 16M$, $m \le 5$): $-0.250$ ($-0.092$ from odd, $-0.158$ from even conductors $8s'$). **Right sign, one fifth of the size.** *(computed)*

*Reading.* For prime sums (9b–9l) the non-square dual frequencies are a small remainder and the dual squares are the whole deficit. For the moments of $L$-values they are not: the sum over $n$ of $d(n)\chi_k(n)$ carries, through the non-square frequencies $\ell$, the sums $\sum_s d(s)s^{-1/2}\chi_\ell(s)\hat\Phi(\ell X/s)$, which are themselves $L$-value-sized (Soundararajan's $k \ne \square$ terms, which contribute to the main term of the second moment by a contour shift). The lesson of 9h at the level of $L$-values: the dual squares shift the mean of each character, and the rest is the Wick/recipe structure, which for $L^2$ is four fifths of the off-diagonal. The kernel is therefore the right object for prime sums and for $\log L$ at the level of its prime part (9l), not for moments of $L$ itself. The first moment's off-diagonal ($-0.3\,\%$) is of the size the kernel allows (all $c \ll M$, $K \approx 0$), consistent. *(empirical; one $M$)*

### 9o. The odd-character kernel and the $k \bmod 4$ asymmetry: a second kernel, derived and registered (loop 39, 07:27–07:33 UTC; `knots/tail_all_pred.py`, `tail_all_exact.py`, `tail_all_classes.py`, `oddkernel.py`, `REGISTERED_9o.txt`, logs)

*Pooled all-odd-primes tails (registered first, `tail_all_pred_P2000.log` → `tail_all_exact_P2000.log`, $P = 1999$, $N = 302$).* Variance predicted $218.09 / 240.68$ at $u = 1.4 / 1.6$, exact $218.44 / 240.50$ ($0.16\,\%$, $0.08\,\%$); $E|S_k|$ to $0.3\,\%$ and $1.1\,\%$; but the tails beyond $2.5\sigma$ and $3\sigma$ are $0.0167 / 0.0047$ and $0.0166 / 0.0040$ against Gaussian $0.0124 / 0.0027$: **heavier than Gaussian, unlike the single-class family of 9i.** *(registered; variance pass, tails fail)*

*Diagnosis (exact, per class $k \bmod 4$, $u = 1.4$).* $\mathrm{Var} = 198.7$ for $k \equiv 1$ and $238.2$ for $k \equiv 3 \pmod 4$: the two classes have different variances and the pooled family is a mixture. With $A_k = \sum_{p\equiv1}(k/p)$, $B_k = \sum_{p\equiv3}(k/p)$ and $S_k = A_k + \varepsilon_kB_k$ ($\varepsilon_k = \pm1$ by $k \bmod 4$), the cross term $-2\varepsilon E[A_kB_k]$ is $+44.2$ in class $1$ and $-3.7$ in class $3$ (pooled $+20.2$).

*Derivation (heuristic, same principle).* For a mixed pair $D = pp'$, $(D/k)$ as a function of odd $k$ is the even primitive character $\chi_{-4}\chi_{-D}$ of conductor $4D$; restricted to a class $k \equiv c \pmod 4$ it is $\tfrac12[\chi_{-4}\chi_{-D} \pm \chi_{-D}]$, the second part the **odd** primitive character $\chi_{-D}$ of conductor $D$. The even part gives the kernel of fact 2105 ($K_{\rm mix}$: odd dual squares of $4D$). The odd part has its own dual squares: the one-sided sum of an odd character dualises with the sine transform $\Phi_s(\eta) = 2\int_0^\infty\Phi(x)\sin(2\pi\eta x)\,dx$, prefactor $X/\sqrt D$, odd-$b$ refund one half, and with $g(y) = \Phi_s(y^2)$, $g(0) = 0$, the $j$-Poisson has **no boundary term**: $\sum_{j\ge1}g(j/J) = \tfrac12J\hat g(0) + J\sum_{m\ge1}\hat g(mJ)$, the first cancelling over $a$ by $\sum\mu(a)/a = 0$. Hence
$$E_k\big[\chi_{-D}(k)\big] = -\frac{1}{\sqrt D}K_{\rm odd}(J),\qquad K_{\rm odd}(J) = -\frac{\pi^2}{4F(0)}\,J\sum_{a\ {\rm odd\ sqfree}}\frac{\mu(a)}{a}\sum_{m\ge1}\hat g(maJ),$$
a kernel that vanishes at both ends ($K_{\rm odd} \to 0$ as $J \to 0$ and as $J \to \infty$: an odd character has no Euler–Maclaurin plateau) and peaks near $J \approx 2$ ($K_{\rm odd} = 0.13, 0.50, 0.96, 1.05, -0.58, 0.00$ at $J = 0.5, 1, 1.5, 2, 3, 5$). Class predictions: cross deficit $= \sum_{\rm mixed}(pp')^{-1/2}[K_{\rm mix} \pm K_{\rm odd}]$.

| $u$ | class | predicted cross | exact | predicted $\sigma^2$ | exact |
|---|---|---|---|---|---|
| 1.4 (post hoc) | $k \equiv 1$ | $+45.08$ | $+44.2$ | | $198.7$ |
| 1.4 (post hoc) | $k \equiv 3$ | $-4.07$ | $-3.7$ | | $238.2$ |
| 1.6 (**registered**, 0dc19759) | $k \equiv 1$ | $+49.88$ | $+51.04$ | $215.06$ | $215.43$ |
| 1.6 (**registered**) | $k \equiv 3$ | $-1.36$ | $-2.10$ | $266.30$ | $265.57$ |

Variances to $0.2\,\%$ and $0.3\,\%$; the cross terms to $2\,\%$ and $0.7$ absolute. The two-Gaussian mixture with these variances gives pooled tails $0.0128 / 0.0029$ at $u = 1.6$ (observed $0.0166 / 0.0040$; single Gaussian $0.0124 / 0.0027$; `knots/mixture_tails.log`), so the mixture explains only a small part of the pooled tail excess: the excess is within the classes. **Open:** within each class the excess kurtosis is positive ($+0.10 / +0.17$ at $u = 1.4$, $+0.30 / +0.08$ at $u = 1.6$), unlike the single-class family of 9h; a finer residue structure ($k \bmod 8$ through $(2/k)$ is not involved; candidates: the joint distribution of $A_k$ and $B_k$, whose variances differ) is the next diagnostic. *(derived; registered pass at $u = 1.6$)*

**Reading.** The Legendre matrix of all odd primes against odd squarefree conductors has two deficit kernels, one for each parity of the pair character: the cosine kernel $K$ (even characters, with an Euler–Maclaurin plateau $-1/\sqrt{pp'}$) and the sine kernel $K_{\rm odd}$ (odd characters, no plateau, a finite-conductor bump near $pp' \approx 4M$). The second is invisible in the families $8d$ of the literature (one residue class) and is ours as far as the gate of 9j goes.

**Within-class cumulants: not dual squares (loop 40, 07:34–07:40 UTC; `knots/ab_joint.py`, `k31_pred.py`, logs).** Per class at $u = 1.6$ ($P = 1999$) the joint cumulants of $(A_k, B_k)$: class $1$: $\kappa_{40} = -701$, $\kappa_{04} = -787$, $\kappa_{31} = +2128$, $\kappa_{13} = +2416$, $\kappa_{22} = -455$ ($\kappa_4(S) = 13957 = +0.30\,\mathrm{Var}^2$); class $3$: $+253, +352, +202, +430, +1234$ ($\kappa_4(S) = 5484$). So $A_k$ and $B_k$ are each close to Gaussian and the non-Gaussianity of $S_k$ sits in the mixed cumulants $\kappa_{31}, \kappa_{13}$ (class $1$) and $\kappa_{22}$ (class $3$). The quadruple dual-square terms (characters $(p_1p_2p_3q/k)$, kernels $K_{\rm mix} \pm K_{\rm odd}$ at $J = \sqrt{p_1p_2p_3q/M}$) predict $\kappa_{31} \approx 20$, $\kappa_{13} \approx -21$ (class $1$): **two orders of magnitude too small.** The same gap exists in the single class: $\kappa_{40} = -701$ against the Rademacher-plus-pairs accounting $-2N_1 + 12\Delta_A \approx -90$ (9h's residuals $-557, +70, -77$ were the same thing). So the higher cumulants of the prime Legendre sums over squarefree conductors are governed by the non-square dual frequencies, for which the "Wick products of pair means" picture of 9h is only a first approximation (it fixes the $\Delta_2^2$ scale, not the $O(N\Delta_2)$ terms). The variances (two kernels) are complete; the fourth cumulants are open at the $10\,\%$ level of $\mathrm{Var}^2$ in the mixed case and at $4\,\%$ in the single class. *(computed; open)*
