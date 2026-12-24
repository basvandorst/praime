# Structure of the cross-cell profile F(a, b): geometric-mean hypothesis refuted, full two-variable profile universal (registered 10/10, r = 0.93)

Fork scratch, no git. Files: `structure.py` (F(a,b) from a lattice file, 150-resample group bootstrap, (m2, d) tables), `models.py` (model fits),
`lattice_u.py`, `lattice_part.py`, `lattice_part10.py` (column sums, unweighted only; the last with a 0.34 prime subsample), `merge.py`, `merge2.py`,
`verdict*.py`, `PREDICTION.txt` (registered 18:16:53 UTC; amendment with the exact training values 18:20:09 UTC, both before any fresh value was read),
logs: `structure_train.log`, `models_train.log`, `structure_fresh*.log`, `verdict_fresh4.log`, `verdict_fresh10.log` (raw subsample), `verdict_fresh10_rescaled.log`, `rescale.log`.

Definitions as in z_onemap: cells $x_i = x_0 2^{i/6}$ of primes $p \equiv 1 \pmod 4$, $k$-bins $n$, $a = n - i$, $b = n - j$,
$F(a,b) = E_k[S_iS_j - \delta_{ij}P_i]/\sqrt{N_iN_j}$; $m_2 = a + b$ (twice the mean offset of $k$ from the geometric mean $\sqrt{pp'}$), $d = a - b$ ($\log_2(p'/p)$ in sixth-octaves).

## 1. Training lattice (z_onemap/train.npz, $x_0 = 10^5$, 10 cells, 8886 primes) *(computed)*

Diagonal $F(a,a)$ is the 9jj profile $V(r)$ at $r = 2^{a/6}$: peak $+0.227 \pm 0.012$ at $a = 0$ ($k \approx p$), dip $-0.054, -0.057, -0.013, -0.060, -0.061$ at $a = 1..5$ ($r = 1.12$–$1.78$), then small oscillations; below $p$: $-0.077$ at $r = 0.71$, $+0.061$ at $r = 0.50$, $+0.094$ at $r = 0.40$, $-0.043$ at $r = 0.31$.

Models for the 504 off-diagonal cells ($-12 \le a, b \le 20$, $|d| \le 12$), $\chi^2$ with bootstrap s.e. (with an s.e. floor of 0.015 in brackets):

| model | $\chi^2/504$ |
|---|---|
| M0: $F = 0$ off the diagonal | 8885 (1372) |
| **M1 (H1): $F = F_0((a+b)/2)$, geometric mean** | **37282 (5892)** |
| M2: $F = F_0(m)\,g(d)$, $g$ fitted | 6286 (1078); $g(1) = 0.77$, $g(d \ge 2) \approx 0$ ($-0.2$ to $+0.15$) |
| M3: $F = u(a) + u(b)$ | 20186 (3439) |
| M5: $F = F_0(\min(a,b))$ | 53742 (7368) |
| M6: $F = F_0(\max(a,b))$ | 36522 (6391) |

**H1 is refuted** (4 times worse than $F = 0$), in every region (below both primes, near, above both). The diagonal structure extends only to $|d| = 1$ (overlapping ratio bins); for $|d| \ge 2$ the geometric mean does not organise $F$. Neither $\min$ nor $\max$ does (so the $\mathbb F_q[t]$ guess "orthogonality side depends on the smaller prime only" fails too). Yet $F \ne 0$ off the diagonal: SVD of the $[-12, 20]^2$ block has a flat spectrum (0.33, 0.31, 0.24, 0.23, ...), no low-rank form; the most significant cells are at $5$–$15$ bootstrap s.e. ((9,6) $+0.071$, (4,3) $-0.049$, (−5,−6) $+0.098$, (0,−1) $+0.063$, ...).

## 2. Fresh lattices and registered verdict

Fresh A: $x_0 = 4\cdot10^5$, 4 cells ($[4\cdot10^5, 6.35\cdot10^5)$, 8953 primes, all of them), $k \le 5\cdot10^6$, $d \le 3$ only (my error: the registered $d = 6, 9$ cells need $\ge 10$ cells; a 6-cell run was killed by its own timeout).
Fresh B: $x_0 = 4\cdot10^5$, 10 cells ($[4\cdot10^5, 1.27\cdot10^6)$), a random $0.342$ subsample of the primes (10940), $k \le 5\cdot10^6$.
**Normalisation correction (post hoc, forced):** $F$ is extensive in the cell population: $F \approx N_{\rm cell}\times$(mean pair correlation), so the subsample gives $F_{\rm sub} = 0.342\,F$ (raw: $(0,0) = 0.075$, shape preserved, correlations 0.90–0.99 per $d$). Fresh B values were multiplied by $N_{\rm full}/N_{\rm sub} = 2.924$ with a $2.5\,\%$ systematic from the per-cell spread of the fraction (`rescale.log`). Fresh A needed no correction.

| cell $(a,b)$ | train | fresh A ($d \le 3$) | pull | fresh B (rescaled) | pull |
|---|---|---|---|---|---|
| (0,0) | $+0.227 \pm 0.012$ | $+0.228 \pm 0.013$ | $+0.08$ | $+0.220 \pm 0.017$ | $-0.31$ |
| (1,1) | $-0.054 \pm 0.008$ | $-0.054 \pm 0.006$ | $-0.06$ | $-0.043 \pm 0.012$ | $+0.77$ |
| (−1,−1) | $-0.030 \pm 0.008$ | $-0.045 \pm 0.008$ | $-1.26$ | $-0.042 \pm 0.012$ | $-0.87$ |
| (1,−2) | $-0.043 \pm 0.006$ | $-0.036 \pm 0.011$ | $+0.48$ | $-0.034 \pm 0.010$ | $+0.73$ |
| (2,−1) | $-0.044 \pm 0.007$ | $-0.046 \pm 0.011$ | $-0.21$ | $-0.047 \pm 0.009$ | $-0.30$ |
| (3,−3) | $+0.017 \pm 0.008$ | | | $+0.016 \pm 0.014$ | $-0.05$ |
| (2,−4) | $-0.028 \pm 0.009$ | | | $-0.026 \pm 0.015$ | $+0.13$ |
| (4,−2) | $-0.002 \pm 0.008$ | | | $-0.000 \pm 0.012$ | $+0.11$ |
| (4,−5) | $+0.024 \pm 0.017$ | | | $+0.036 \pm 0.031$ | $+0.35$ |
| (5,−4) | $-0.008 \pm 0.015$ | | | $-0.020 \pm 0.029$ | $-0.36$ |

- (A) within 2 combined s.e.: fresh A 5/5, fresh B **10/10** (worst pull 0.87). Refutation (> 4 s.e.) not triggered. **Pass.**
- (B) $F(1,-2) < 0$, $F(2,-1) < 0$, $|F(3,-3)| < 0.05$: **pass** (both lattices where defined).
- (C) H1 refuted independently on fresh B: $F(3,-3) = 0.016$, $F(4,-5) = 0.036$, $F(5,-4) = -0.020$, all $< 0.1$ where H1 predicts $\approx 0.23$ and $\approx 0.13$: **pass**.
- (D) reproducibility of the off-diagonal field, Pearson $r$ over the 220 cells with $2 \le a - b \le 12$: fresh A (61 cells, $d \le 3$) $r = 0.976$; fresh B $r = 0.925$; per $d$: 0.99, 0.92, 0.96, 0.92, 0.96, 0.96, 0.90, 0.92, 0.91 for $d = 1..9$. **Pass**; the off-diagonal structure is arithmetic, not noise.
- Whole-profile consistency: fresh A vs train $\chi^2 = 77/219$ cells; fresh B (rescaled) vs train $212/537$; fresh off-diagonal vs zero $3671/186$ and $3122/504$.

The diagonal reproduces bin by bin including its fine oscillation (fresh A vs train at $r = 0.40$: $+0.082$ vs $+0.094$; $r = 0.50$: $+0.062$ vs $+0.061$; $r = 0.71$: $-0.064$ vs $-0.077$; $r = 0.31$: $-0.041$ vs $-0.043$).

## 3. Reading

1. The $\mathbb F_q[t]$ guess (self-dual point at the geometric mean, 9gg Theorem 2$''$) does **not** transfer: in $\mathbb Z$ the near-field structure of $F$ is not a function of $k/\sqrt{pp'}$. The peak at $k \approx p$ needs both primes within one sixth-octave of $k$ ($g(1) = 0.77$, $g(2) \approx 0$): it is a $k \approx p \approx p'$ phenomenon, consistent with the shared-shift (square-core) picture of loop 131, not with a conductor-$pp'$ picture.
2. $F(a,b)$ is nevertheless a universal, finely structured two-variable function (same at $10^5$ and $4\cdot10^5$ to $r = 0.93$–$0.98$ over 220–61 off-diagonal cells), with no low-rank or separable form. Its diagonal shows sign-alternating structure at sixth-octave resolution ($r = 0.40$ and $0.50$ positive, $0.45$ and $0.71$ negative, $0.31$ negative): it looks like rational resonances of $k/p$ (1/2, 2/5, 5/9?), but $1/3$ ($a \approx -9.5$) shows nothing. Out of scope; noted.
3. Caveat for 9pp: $F$ is extensive in the cell population ($\propto N_{\rm cell}$, i.e. $\propto$ lattice width$/\log p$), so "$F$ depends only on $(a,b)$" holds for a fixed lattice width up to a $1/\log p$ drift ($\approx 10\,\%$ between $10^5$ and $4\cdot10^5$; the 9pp pulls were all $-0.1$ to $-0.35$, consistent). The intensive universal object is the per-pair correlation in kernel units.

Labels: section 1 computed; registration and verdict registered (A–D pass; one post hoc normalisation of fresh B, declared); section 3 reading.
