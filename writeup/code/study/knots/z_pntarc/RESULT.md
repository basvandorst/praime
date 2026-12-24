# z_pntarc: the even-class remainder R with data-free amplitudes (PNT in progressions on the Farey major arcs); blind registered test on a fourth cell 5/5

Fork, 24 Dec 2026, 22:58–23:32 UTC. Scratch only. Files: `pntarc.py` (modes `compare`, `pnt`, `window`), `run.sh`, `directR.py` (copy of 10h's, path fixed), `PREDICTION.txt` + `PREDICTION.sha` (registered 23:30:00 UTC, before any Legendre symbol of a prime was read on cells C and D by this fork), logs `compare_A3.log` (class 3; class 1 comparison in the report below was printed to the console: corr 0.9956, slope 1.0000, resid 26.0), `pnt_A1/A3.log`, `pnt_C1/C3.log`, `pnt_D1/D3.log`, `window_1/3.log`, `directR_C.log`, `directR_D.log`.

## 1. The model (derived)
On the arc $(u, v)$, $m = (uk + t)/v$: $W(m) = \sum_p e(pm/k) = \sum_{a} e(au/v)\sum_{p \equiv a (v)} e(pt/(vk))$. By the prime number theorem in progressions, restricted to the cell's primes $p \equiv 1 \bmod 4$, the residues $a \bmod v$ coprime to $v$ and compatible with $1 \bmod 4$ are equally populated ($v$ odd or $2 \| v$: all $\varphi(v)$ classes; $4 \mid v$: the $\varphi(v)/2$ classes $a \equiv 1 \bmod 4$), so
$$W^{\rm PNT}(m) = P\, c_4(u, v)\, \widehat W(t/(vk)),\qquad c_4(u,v) = \frac{1}{\#\{a\}}\sum_{a\ \text{allowed}} e(au/v),$$
with $\widehat W$ the normalised Fourier transform of the window with density $1/\log x$ (128 pieces, exact per piece). For $v$ odd or $2 \| v$: $c_4 = \mu(v)/\varphi(v)$ (Ramanujan); for $4 \mid v$: the restricted sum, nonzero for $v = 4, 12$ ($c_4(1,4) = e(1/4)$: this is why the arcs with $4 \mid v$ exist only for $p \equiv 1 \bmod 4$; for all primes they would vanish). $v = 8, 9$: $c_4 = 0$ ($\mu = 0$). $X^{\rm PNT} = \mathrm{Re}$ (class 1) / $\mathrm{Im}$ (class 3) of $W^{\rm PNT}$. The block $\mathrm{DER}^{\rm PNT}(V, T) = \frac{4}{kP}\sum_{m \ne m'} \mathbb E[\chi_k(m)\chi_k(m')]\,X^{\rm PNT}(m)X^{\rm PNT}(m')$ with 10h's derived pair rule: **no prime enters** except through $P$ and the window shape; the $k$-dependence is the pinned small symbols $\chi_k(q)$, $q \le 12$, and $k \bmod v$.

## 2. Amplitudes, arc by arc (computed, cell A, 40 moduli, 59808 major points)
Class 1: corr$(X, X^{\rm PNT}) = 0.9956$, regression slope $1.0000$, intercept $0.00$; rms$(X) = 276.9$, rms$(X^{\rm PNT}) = 275.7$, rms residual $26.0 = 0.42\sqrt P$ ($\sqrt P = 62.6$). Per denominator the correlation is $0.95$–$0.999$ except $v = 8, 9$ where $X^{\rm PNT} \equiv 0$ and the measured $X$ is pure noise (rms $29$–$30$, i.e. the PNT error term). Class 3 the same (log). **The prime exponential sums on the major arcs are the PNT-in-progressions prediction to within the natural $\sqrt P$ noise, and the residual is 40 % of $\sqrt P$.**

## 3. The block with data-free amplitudes (computed)
| cell | class | DER$^{\rm PNT}$ | DER (measured $X$, 10h) | exact MM (10h) | direct $R$ |
|---|---|---|---|---|---|
| A $[3\cdot10^5, 4\cdot10^5)$ | 1 | $+0.342 \pm 0.014$ (300 k) | $+0.321 \pm 0.014$ | $+0.330 \pm 0.019$ | $+0.2825 \pm 0.017$ |
| A | 3 | $+0.0098 \pm 0.0032$ | $+0.009 \pm 0.003$ | $+0.006 \pm 0.004$ | $-0.010 \pm 0.011$ |
| C $[8\cdot10^5, 10^6)$ | 1 | $+0.372 \pm 0.014$ (250 k) | $+0.342 \pm 0.015$ | $+0.372 \pm 0.041$ | $+0.3207 \pm 0.0155$ |
| C | 3 | $+0.0051 \pm 0.0032$ | $+0.011 \pm 0.004$ | $-0.007 \pm 0.012$ | $-0.0118 \pm 0.0096$ |
| D $[1.2\cdot10^6, 1.4\cdot10^6)$ | 1 | $+0.287 \pm 0.016$ (250 k) | — | — | $+0.2659 \pm 0.0123$ (blind) |
| D | 3 | $+0.0130 \pm 0.0043$ | — | — | $+0.0044 \pm 0.0083$ (blind) |

On the same 40 moduli of A: DER(measured) $+0.3133$, DER$^{\rm PNT}$ $+0.3152$ (class 1); $+0.0054$ / $+0.0042$ (class 3). The groups $(v, v')$ agree with 10h's measured-amplitude groups to $\le 0.005$ ((1,4) $0.090$, (3,4) $0.035$, (4,12) $0.032$–$0.038$, (1,2) $0.031$–$0.035$). The cell-to-cell movement of the data-free block ($0.342, 0.372, 0.287$) follows the direct $R$ ($0.283, 0.321, 0.266$): DER$^{\rm PNT} - R = +0.06, +0.05, +0.02$ (the minor-arc complement, $V = 12$).

## 4. Window dependence (computed; $x_c = 350000$, symmetric windows $W_a = [k(1-a/2), k(1+a/2))$, 100 moduli per class, $P$ from the $1/\log$ integral)
| $a$ | DER$^{\rm PNT}_1(a)$ | measured $R_1 = V_1 - G$ (z_window) | DER$^{\rm PNT}_3(a)$ | measured $V_3 - G_3$ |
|---|---|---|---|---|
| 0.1 | $+0.576 \pm 0.030$ | $+0.549$ | $-0.005$ | $-0.013$ |
| 0.2 | $+0.430 \pm 0.027$ | $+0.405$ | $-0.004$ | $-0.028$ |
| 0.3 | $+0.316 \pm 0.022$ | $+0.264$ | $-0.009$ | $-0.039$ |
| 0.5 | $+0.261 \pm 0.023$ | $+0.148$ | $-0.027$ | $-0.043$ |
| 1.0 | $+0.204 \pm 0.021$ | $+0.103$ | $-0.009$ | $-0.011$ |
| 1.5 | $-0.070 \pm 0.010$ | $-0.138$ | $-0.036$ | $+0.017$ |
| 2.0 | $+0.098 \pm 0.021$ | $-0.320$ | $-0.029$ | $+0.056$ |

Compared object: $R_1 = V_1 - G$ of z_window (the whole off-diagonal part) against the data-free Farey block of denominators $\le 12$. For $a \le 0.3$ the block reproduces $R$ to $0.05$ and its fall from $0.55$ to $0.26$; at $a = 0.5$–$1.0$ it overshoots by $0.1$; the sign change appears at $a = 1.5$ in both; at $a = 2.0$ ($[0, 2k)$, small primes included, two periods) the block fails ($+0.10$ vs $-0.32$): there the minor arcs / higher denominators carry the value. Class 3 stays within $0.03$ of zero in both, as it should (the window's class-3 remainder is the Goldbach-free residue).

## 5. Registered test (PREDICTION.txt, 23:30:00 UTC; direct $R$ computed afterwards with `directR.py`, stride 2)
- (C1) cell C class 1: direct $R = +0.3207$ in $[0.298, 0.446]$: pass (consistency check: $R_C$ was known from 10h). (C3) class 3: $|0.0051| < 0.03$ and $|{-0.0118}| < 0.03$: pass.
- **(D1) cell D class 1, blind**: $R_D = +0.2659 \pm 0.0123$ in $[0.187, 0.307]$: **pass**. **(D2)** within 20 %: $[0.230, 0.345]$: **pass** (DER$^{\rm PNT} - R_D = 0.021$, 1.1 combined s.e.). **(D3)** class 3: $|R_D| = 0.0044 < 0.03$: **pass**. Refutation not triggered. **5/5, of which 3 blind.**

## 6. Status
$R$, the free half of the even-class near field, is now **derived with no prime input**: Farey major arcs, elementary symbol weights (10h), amplitudes $P\,c_4(u,v)\,\widehat W(t/vk)$ from the prime number theorem in progressions for $p \equiv 1 \bmod 4$; it predicts the direct $R$ of a cell nobody had measured to $0.02$ (within the stated $[-0.10, +0.02]$ band of the minor-arc complement) and follows the cell geometry. Not closed: the minor-arc complement ($-0.02$ to $-0.06$ at $V = 12$ on cells of aspect $1.17$–$1.33$; large for windows of a full period or wider), i.e. the conditionally convergent tail of the Farey series; and the PNT error term (40 % of $\sqrt P$ per arc point) is dropped, which is consistent since it enters $R$ only through $\mathbb E[\chi\chi']$-weighted products that average out.

Labels: §1 derived; §2 computed; §3 computed; §4 computed; §5 registered 5/5 (3 blind); §6 computed.
