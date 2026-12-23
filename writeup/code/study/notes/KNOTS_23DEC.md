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
