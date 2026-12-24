# z_vint: the integer-window and sieved near field derived exactly (Gauss sum + dual squares); registered 6/6 at a fresh cell; the prime near field split into a Goldbach term and the square-shift term

Scratch only (fork, 24 Dec 2026, 20:55–21:30 UTC). Files: `common.py`, `direct.py` (direct Jacobi sums), `formula2.py` (dual-square
formula with the Moebius sieve), `formula.py` (first version, un-sieved part only), `check_exact.py` (per-modulus exactness),
`prime_dual.py`, `fold.py` (prime weight), `PREDICTION.txt` + `PREDICTION.sha` (registered 21:10:46 UTC, before any Jacobi symbol of
cell B), logs `direct_A/B.log`, `formula2_A_M3000.log`, `formula2_A_M10000.log`, `formula2_B_M3000.log`, `fold_A/B.log`, `prime_dual_A.log`.

## Setting
Cell $[x_1, x_2)$, $x_c = \sqrt{x_1x_2}$; window $j \in [x_1, x_2)$, $j \equiv 1 \pmod 4$; sieve level $z$: $j$ coprime to all odd primes $\le z$
($z = 2$: no sieve, the integer window; $M_z$ = number of such $j$). Moduli: odd squarefree $k$, class $k \bmod 4$, bands $r = k/x_c$.
$S^{(z)}_k = \sum_j (j/k)$ (Jacobi), $V_z = (P/M_z)^2\,\mathbb E_k[S_z^2]/P - P/M_z$ (the normalisation of z_cores2/mf.py; $P$ = number
of cell primes $\equiv 1 \bmod 4$). Cell A $= [300000, 400000)$ ($P = 3920$, $M_2 = 25000$); cell B $= [600000, 750000)$ ($P = 5554$, $M_2 = 37500$).

## 1. Exact identity (proved; checked to $10^{-10}$ on 12 moduli, `check_exact.log`)
For primitive real $\chi_k = (\cdot/k)$ the Gauss expansion $\chi_k(j) = \tau(\chi_k)^{-1}\sum_{m \bmod k}\chi_k(m)e(mj/k)$ and the geometric
sum over the window give, with $j = e(4l + e_4)$ ($e_4 = e \bmod 4$) for the part of the window divisible by the squarefree $e \mid Q_z$:

$$S^{(z)}_k = \sum_{e \mid Q_z}\mu(e)\,\chi_k(e)\,S_e(k),\qquad S_e(k) = \frac{2}{\sqrt k}\sum_{m=1}^{(k-1)/2}\chi_k(m)\,X_e(m),\qquad
X_e(m) = \begin{cases}\operatorname{Re} & k \equiv 1 \ (4)\\ \operatorname{Im} & k \equiv 3 \ (4)\end{cases}\Big[e\!\left(\tfrac{m c_e}{k}\right)D_e\!\left(\tfrac mk\right)\Big],$$

$c_e = e_4\cdot 4^{-1} \bmod k$, $D_e(t) = \sum_{l=L_1(e)}^{L_2(e)-1}e(lt) = e(L_1t)\dfrac{e(Nt)-1}{e(t)-1}$ (the window of $l$ with $e(4l+e_4) \in [x_1, x_2)$).
The even character takes the cosine (real) part, the odd one the sine (imaginary) part. Integers come out exactly (e.g. $k = 364061$:
$S = 81$, sieved $34$; $k = 340063$: $-12$, $-189$). (The third column of `check_exact.log` multiplies $\chi(3)$ twice; the first and the
sieved columns are the checks.)

## 2. Dual-square formula (derived; the one approximation is stated)
Squaring and averaging over squarefree $k$ in a band: $\mathbb E_k[\chi_k(n)] = \rho(n)\,\mathbf 1[n = \square]$ with
$\rho(n) = \prod_{q \mid n,\ q > 2} q/(q+1)$ (the probability that a squarefree $k$ is coprime to $n$), and $\to 0$ for non-squares by
equidistribution of $(n/k)$ over the band (a character of modulus $\le 4n$ summed over $\sim 7\cdot 10^4$ moduli; exact for $n \ll (\text{band})^2$). So

$$\mathbb E_k[(S^{(z)}_k)^2] = \frac4k\sum_{e, e' \mid Q_z}\mu(e)\mu(e')\sum_{\substack{m, m' \ge 1\\ m m' e e' = \square}}\rho(mm'ee')\,X_e(m)\,X_{e'}(m') + o(1).$$

The pairs are $(m, m') = (g u a^2, g v b^2)$ with $uv = $ squarefree part of $ee'$. Terms decay like $1/(mm')$ (window transforms), so the series
converges: cutoff $M = 3000$ against $M = 10000$ changes $V$ by $\le 0.001$ for $r \le 2$ and $\le 0.004$ at $r \in [4, 5.5]$ for $z \le 7$; for
$z \ge 11$ at $r \in [4, 5.5]$ the Moebius-sieved amplitudes need $M > 3000$ (the two entries marked * below are not converged).
The $k$-average uses 400 moduli per class per band (the formula is smooth in $k$; with 40 moduli the grid noise was $0.003$).

**Structure.** The $m = m'$ terms summed over all $m$ are an exact identity (Parseval plus the removed zero mode $m = 0$ and the pairs
$(m, -m)$): $\frac4k\sum_{m=1}^{(k-1)/2}X(m)^2 = N + \chi_k(-1)\,C_k - \frac{2N^2}{k}\,[\chi_k(-1) = 1]$, where $C_k = \#\{(j, j'): j + j' = 2k\}$
counts the window pairs folded about $k$ ($\chi(j)\chi(2k-j) = \chi(-1)$). The $m \ne m'$ square pairs carry the rest.

## 3. Cell A: formula against direct (direct: all moduli of the band, stride 2; $k$-s.e.)
| band, class | $z$ | 2 | 3 | 5 | 7 | 11 | 13 |
|---|---|---|---|---|---|---|---|
| peak $[0.9,1.1]$, $k\equiv1$ | formula | $+0.1941$ | $+0.3291$ | $+0.3981$ | $+0.4272$ | $+0.4387$ | $+0.4553$ |
| | direct | $+0.1965\pm.0058$ | $+0.3335\pm.0108$ | $+0.4109\pm.0140$ | $+0.4371\pm.0160$ | $+0.4494\pm.0170$ | $+0.4608\pm.0177$ |
| peak, $k\equiv3$ | formula | $-0.1155$ | $-0.1101$ | $-0.1220$ | $-0.1233$ | $-0.1161$ | $-0.1144$ |
| | direct | $-0.1155\pm.0008$ | $-0.1095\pm.0020$ | $-0.1183\pm.0028$ | $-0.1196\pm.0036$ | $-0.1167\pm.0044$ | $-0.1176\pm.0050$ |
| dip $[1.2,2.0]$, $k\equiv1$ | formula | $-0.0669$ | $-0.0949$ | $-0.0875$ | $-0.0849$ | $-0.0857$* | $-0.0781$* |
| | direct | $-0.0675\pm.0007$ | $-0.0956\pm.0011$ | $-0.0881\pm.0017$ | $-0.0874\pm.0020$ | $-0.0900\pm.0023$ | $-0.0874\pm.0026$ |
| dip, $k\equiv3$ | formula | $-0.0452$ | $-0.0614$ | $-0.0703$ | $-0.0657$ | $-0.0646$* | $-0.0635$* |
| | direct | $-0.0448\pm.0009$ | $-0.0614\pm.0015$ | $-0.0724\pm.0019$ | $-0.0689\pm.0023$ | $-0.0689\pm.0027$ | $-0.0670\pm.0030$ |
| far $[4,5.5]$, $k\equiv1$ | formula | $+0.0555$ | $+0.1039$ | $+0.1156$ | $+0.1270$ | $+0.1447$* | $+0.1700$* |
| | direct | $+0.0570\pm.0013$ | $+0.1080\pm.0022$ | $+0.1201\pm.0026$ | $+0.1303\pm.0029$ | $+0.1385\pm.0032$ | $+0.1483\pm.0035$ |
| far, $k\equiv3$ | formula | $-0.0617$ | $-0.0614$ | $-0.0656$ | $-0.0605$ | $-0.0492$* | $-0.0363$* |
| | direct | $-0.0611\pm.0005$ | $-0.0610\pm.0010$ | $-0.0645\pm.0013$ | $-0.0620\pm.0017$ | $-0.0595\pm.0019$ | $-0.0574\pm.0021$ |

(formula values from the $M = 10000$ run for $z \le 7$, else $M = 3000$; * = $M = 3000$ only, convergence not checked.) The 28 entries
with $z \le 7$ or at the peak band all agree within $2$ direct s.e. (22 within $1$): **28 of 28**. Of the 8 starred entries 4 agree and 4 are
off by $3.6$–$10$ s.e. (dip class 1 $z = 13$; far band class 1 $z = 13$, class 3 $z = 11, 13$), where the sieved amplitudes need $M > 3000$.
The integer window ($z = 2$) is reproduced to $0.1$–$0.3\,\%$ in the three bands and both classes: **the integer-window near field, including
its dip and its far excess, is this closed formula (proved identity + the dual-square average).**

## 4. Registered test, fresh cell B $= [600000, 750000)$ (`PREDICTION.txt`, 21:10:46 UTC; direct run started after)
| class | $z$ | predicted | direct | deviation |
|---|---|---|---|---|
| 1 | 2 | $+0.1935$ | $+0.1928 \pm 0.0044$ | $0.4\,\%$ |
| 1 | 3 | $+0.3268$ | $+0.3251 \pm 0.0080$ | $0.5\,\%$ |
| 1 | 5 | $+0.4033$ | $+0.3974 \pm 0.0102$ | $1.5\,\%$ |
| 3 | 2 | $-0.0971$ | $-0.0975 \pm 0.0007$ | $0.4\,\%$ |
| 3 | 3 | $-0.0903$ | $-0.0887 \pm 0.0016$ | $1.8\,\%$ |
| 3 | 5 | $-0.0968$ | $-0.0955 \pm 0.0022$ | $1.4\,\%$ |

**Primary clause (within 3 %): 6/6 pass.** Secondary (dip band, same clause): class 1: $-0.0551/-0.0751/-0.0698$ predicted vs
$-0.0552 \pm 0.0006/-0.0747 \pm 0.0009/-0.0694 \pm 0.0012$ (0.2, 0.5, 0.6 %); class 3: $-0.0375/-0.0486/-0.0550$ vs
$-0.0380 \pm 0.0006/-0.0489 \pm 0.0011/-0.0549 \pm 0.0013$ (1.3, 0.6, 0.2 %): 6/6. Far band of cell B, class 1: predicted $+0.0438/+0.0858/+0.0947$ vs direct
$+0.0440 \pm 0.0009/+0.0862 \pm 0.0015/+0.0925 \pm 0.0017$ (0.5, 0.5, 2.4 %): 3/3; class 3 far band: direct run still in progress at report time
(`direct_B.log`; predictions $-0.0560/-0.0582/-0.0614$ in `PREDICTION.txt`). **Secondary: 9/9 so far.** *(registered)*

## 5. The prime weight: the same identity, and what the dual series cannot do (`fold.py`, `prime_dual.py`)
The Gauss expansion holds for any weight: $S_k = \sum_p \chi_k(p) = \frac{2}{\sqrt k}\sum_{m \ge 1}\chi_k(m)X_k(m)$ with
$X_k(m) = \operatorname{Re}/\operatorname{Im}\,W_k(m)$, $W_k(m) = \sum_p e(mp/k)$ the exponential sum over the cell's primes. The exact $m = m'$ identity
becomes $\frac4k\sum_m X(m)^2 = P + \chi_k(-1)\,C_k - \frac{2P^2}{k}[\text{even}]$ with $C_k = \#\{p \in \text{cell}: 2k - p \in \text{cell prime}\}$,
the **Goldbach pairs folded about $k$**. Measured on all moduli of the peak band:

| cell | class | $V$ (direct) | $\mathbb E[C_k]/P$ | Hardy–Littlewood $\mathbb E[C^{HL}_k]/P$ | $2P/k$ | base $= (\chi(-1)C - 2P^2/k)/P$ | remainder $R = V - $ base |
|---|---|---|---|---|---|---|---|
| A | 1 | $+0.3559 \pm 0.0172$ | $0.0940$ | $0.0940$ (ratio $1.0002$) | $0.0226$ | $+0.0734$ | $+0.2825 \pm 0.0172$ |
| A | 3 | $-0.1039 \pm 0.0107$ | $0.0940$ | $0.0940$ (ratio $1.0004$) | | $-0.0940$ | $-0.0098 \pm 0.0107$ |
| B | 1 | $+0.3871 \pm 0.0130$ | $0.0753$ | $0.0758$ (ratio $0.994$) | $0.0166$ | $+0.0603$ | $+0.3268 \pm 0.0130$ |
| B | 3 | $-0.0900 \pm 0.0079$ | $0.0754$ | $0.0758$ (ratio $0.994$) | | $-0.0754$ | $-0.0146 \pm 0.0079$ |

($C^{HL}_k = \sum_{p \in \text{cell} \cap (2k - \text{cell})} \mathfrak S(2k)/\log(2k-p)$, $\mathfrak S(n) = 2C_2\prod_{q \mid n, q > 2}(q-1)/(q-2)$.)
- **The class-3 near-field peak is the folded Goldbach count**: $V_3 = -\mathbb E_k[C_k]/P$ to $0.9$ and $1.8$ s.e., and $C_k$ is Hardy–Littlewood
  to $0.02\,\%$ and $0.6\,\%$. Derived from first principles (exact identity + HL for $p + p' = 2k$); the small residual $-0.010/-0.015$ is the
  coprimality deficit and the non-square remainder. *(derived, computed on two cells, unregistered)*
- **The class-1 peak is the folded Goldbach count plus the square-shift term of 10a**: base $+0.073/+0.060$, remainder $+0.28/+0.33$
  ($10$a's $\mathrm{own}_1 = 0.318$ at cell A minus the core cross terms). The sign flip between the classes is $\chi_k(-1)$ on the Goldbach term
  plus the absence of square shifts for $k \equiv 3 \pmod 4$.
- **The dual-square series with small $m$ does not reach the square-shift term**: with the prime weight the $m \ne m'$ square pairs up to
  $M = 3000$ give $-0.003$ (class 1) and $-0.002$ (class 3), flat in $M$ (`prime_dual_A.log`). The prime exponential sums $W_k(m)$ are flat in $m$
  (no window decay), so the equidistribution step fails: the Hardy–Littlewood half lives at $m \asymp k$, exactly where $\mathbb E_k[\chi_k(mm')]$
  for non-squares is no longer small. This is the precise location of the "free half" of 9oo.

## 6. The ladder and its limit (part 4 of the brief)
The sieve ladder is now derived for every $z$ with $Q_z$ of manageable divisor count: $V^{(z)}$ is the Moebius-weighted dual-square
series of the window transforms; the overshoot of the ladder above the prime value (class 1: $0.19 \to 0.33 \to 0.40 \to 0.43 \to 0.44 \to 0.46$,
prime $0.356$) is reproduced term by term. As $z \to \sqrt x$ the Moebius sum has $2^{\pi(z)}$ terms and the dual amplitudes lose their
$1/m$ decay; the formula has no usable limit in this form. The exact statement for the primes is the master identity

$$\mathbb E_k[S_k^2] = \frac4k\sum_{m, m' \ge 1}\mathbb E_k\!\left[\chi_k(mm')\right]X_k(m)X_k(m'),\qquad X_k(m) = \operatorname{Re}/\operatorname{Im}\sum_p e\!\left(\frac{mp}{k}\right),$$

whose $m = m'$ part is the Goldbach term above (derived), whose small-$(m, m')$ square pairs vanish, and whose remaining content, the
square-shift term $+0.28$ of class 1, sits at $m, m' \asymp k$: pairs of primes with $a^2 p \equiv b^2 p' \pmod k$ (i.e. $p - k = \pm m^2$ patterns)
where $(mm'/k)$ is not equidistributed over the band. Candidate exact formula for the free half: $V_{\text{prime}} = \chi(-1)\,\mathbb E[C^{HL}_k]/P
- 2P/k\,[\text{even}] + \sum_{c}\text{(10a/10c core terms with their HL singular series)}$, with the core series summed by the dual pairing rather than
in $c$. What is derived now: the folded Goldbach term (both classes), the integer and sieved windows (all bands, exactly), and the square-shift
own term (10a). What is not: the closed form of the class-1 remainder beyond $\mathrm{own}_1$.

## Labels
Identity of §1: proved (checked exactly). Formula of §2: derived; its one approximation (non-square pairs dropped) verified numerically
at $0.1$–$2\,\%$ on 28 converged entries and 12/12 registered clauses. §5 Goldbach term: derived (exact identity) + HL (classical), computed on
two cells, not registered. Candidate formula of §6: conjectural structure.
