# The collective cancellation of the depth-phase part: in phase it cancels, in quadrature it survives (fork h127, loops 835–840, 25 Dec 2026, 23:52 UTC)

Convention of h100/h120: lower hull of $\{(a, \lfloor Y/a\rfloor + 1): Y^{0.41} < a \le \sqrt Y\}$; directions, model indicator $F_v$, profile $f_v(\varphi)$, $P_v = \int_0^1 f_v$, pure part $P = \sum_v (f_v(\varphi_v) - P_v)$, mixed part $\mathrm{Mix} = \sum_v (F_v - f_v(\varphi_v))$ from `hullmodel.py` (copied from h120, `LAMBDA = 40`). $B$ = lattice points on the hull boundary. Fresh data: seed 2027 at $10^8$ (200 $Y$) and $10^9$ (100 $Y$) (`ha.py`), and 2048 consecutive $Y$ from $100\,012\,345$ (`hb.py`, four chunks; `fft.py`, `quad.py`). Predictions registered before the runs: `PREDICTION.txt`, sha256 in `REGISTERED.sha256` (23:42 UTC).

## 1. Registered predictions and outcomes

| | prediction | outcome | verdict |
|---|---|---|---|
| H-A slope | slope of Mix on $P$ is $-1$ within 1.5 s.e. at both scales; $\lvert\text{slope} + 1\rvert \le 0.10$ at $10^8$ | $-0.918 \pm 0.063$ ($10^8$, 200), $-0.970 \pm 0.105$ ($10^9$, 100), $-1.034$ (2048 consecutive) | holds |
| H-A conditional variance | $\mathrm{Var}(V \mid P\text{-tercile})$ equal within factor 1.4 | $89, 76, 102$ at $10^8$ (factor 1.34); $225, 312, 351$ at $10^9$ (factor 1.56, 33 per tercile) | holds at $10^8$, marginal at $10^9$ |
| H-A correlation | $\mathrm{corr}(P, V)$ within $\pm 0.15$ | $0.097$, $0.025$, $-0.066$ | holds |
| H-B lines of $P$ | power of $P$ at the depth periods $\sqrt{Y/n}$ | $P$: 51 % of its power at periods 500–1000, 28 % at 300–500, 0.3 % above 2048; lines at $n \approx 215, 382, 858$ ($\lambda \approx 0.6$–$5$) | holds |
| H-B $V$ at the lines | $V - \bar V$ at the 8 strongest lines of $P$ at the noise floor ($S_V/S_P \le 0.3$) | $S_V/S_P$: $0.68, 0.57, 0.32, 0.09, 0.18, 0.00, 0.13, 0.18$ (mean $0.27$) but $S_V/(\text{local median of } S_V) = 61, 60, 25, 5.6, 4.9, \ldots$ (mean $20$) | **refuted**: $V$ has strong power at $P$'s lines |
| H-B low frequencies | power of $V$ at periods $\ge 1000$ unchanged when $P$ is regressed out (ratio $\ge 0.8$) | $1.02$; $V$ has 42 % of its power above period 1000, $P$ has 3 % | holds |
| H-C locality | per $x$-interval (8 of equal expected count) slope of $\mathrm{Mix}_I$ on $P_I$ in $[-1.3, -0.7]$; cross slope in $[-0.3, 0.3]$ | same-interval slopes $-0.56$ to $-0.79$ ($10^8$), $-0.67$ to $-0.81$ ($10^9$); cross slopes $-0.04$ to $-0.15$ with cross correlations $-0.13$ to $-0.41$ | **refuted** as stated: about three quarters of the compensation is local to the interval, the rest comes from the other intervals |
| H-E boundary points | $\mathrm{corr}(P, B) \ge 0.3$, $\mathrm{corr}(P, B/V) \ge 0.3$ | $0.12, 0.14$ (random $Y$), $0.26$ (consecutive); $B/V$: $0.06, 0.11$ | **refuted** (weak positive only) |

Also: $\mathrm{corr}(V, B) = -0.58, -0.54, -0.44$ (more vertices, fewer boundary points per edge; not registered).

## 2. The finding: $V$ responds to the depth phases in quadrature (post hoc, exploratory, not registered)

On the 2048 consecutive $Y$ (`quad.py`): $\mathrm{corr}(V, P) = -0.07$ but $\mathrm{corr}(V, \mathcal H[P]) = 0.41$, where $\mathcal H$ is the discrete Hilbert transform (every line rotated by a quarter period). The cross-correlation of $V(Y + L)$ with $P(Y)$ is $-0.07$ at $L = 0$, $+0.51$ at $L = 150$, $-0.46$ at $L = -125$, $-0.51$ at $L = 425$: a quarter of the dominant periods $512$–$683$; $V$ lags $P$ by a quarter period. Per line, $\hat V/\hat P$ at the three strongest lines of $P$ has modulus $0.82, 0.76, 0.56$ and phase $-0.42\pi, -0.33\pi, -0.64\pi$; $\widehat{\mathrm{Mix}}/\hat P$ has modulus $1.13, 0.86, 1.34$ and phase $-0.73\pi, -0.73\pi, -0.87\pi$ (near anti-phase, not exactly). Regression $V - \bar V \approx -0.06\,P + 0.37\,\mathcal H[P]$ explains 18 % of $\mathrm{Var}\,V$; for $B$: $1.30\,P - 0.93\,\mathcal H[P]$, 10 %.

Reading. The in-phase statement of h120 stands: the depth-phase profile $f_v(\varphi_v)$ summed over directions is cancelled by the mixed part at slope $-1$ (H-A). But the depth phases are not absent from $V$: each strong depth line of $P$ reappears in $V - \bar V$ with $0.3$–$0.8$ of its amplitude, rotated by about a quarter period. The net response of the vertex count to the depth phase of a direction is therefore a quarter-period shift of the direction's own edge-probability profile, not zero. With a sawtooth-like profile (the first chord length $W_0 = \sqrt{8\varphi/\lambda}$ jumps at $\varphi = 0$) this says: $V$ responds to the slope of the profile, not to its value. A derivation is open (section 4).

## 3. Exact facts behind the mechanism (proved; checked in `hd_check.py` at $Y = 10^6 + 3$ and $10^8 + 7$)

Let $P_i = (x_i, y_i)$ be the vertex between consecutive edges $e_{i-1}, e_i$ of the chain and $v = (q, -p')$ a primitive direction with slope strictly between theirs. Then the supporting line of the integer hull in direction $v$ passes through $P_i$ only, so $F_v = 0$, and:

1. $\varphi_v = \{\delta_v\}$ and $j_v = \lfloor\delta_v\rfloor$, where $\delta_v = p'x_i + qy_i - 2\sqrt{qp'(Y + 1)} \ge 0$ is the depth of the vertex in direction $v$ and $j_v$ the index of the first non-empty line (0 mismatches on 472 and 2945 non-edge directions).
2. $\delta_v < \lambda_v/2$ up to $O(\lambda^2/G)$: the chord of the line through $P_i$ has lattice length $W = \sqrt{\delta(\delta + 2G)}/n < 2$ because it holds exactly one lattice point of the region (0 violations; $\max \delta_v/(\lambda_v/2) = 0.863, 0.972$).
3. Tiling: $\sum_{\text{edges}} q_i(k_i - 1) = x_{\rm last} - x_{\rm first}$ ($711$, $8094$: exact).

So over a Farey interval of non-edge directions the pure terms are $f_v(\{\delta_v\}) - P_v$ with $\delta_v$ a smooth function of the slope of $v$ at the fixed vertex: a Weyl-type sum of a smooth function at Farey fractions, not a telescoping sum. **Farey telescoping (H-D) is refuted as an identity**; what survives is equidistribution of $\{\delta_v\}$ over the non-edge directions of each interval, which is a statistical statement.

## 4. What this means for the every-$Y$ constant

1. h120's consequence (1) ("Theorem H bounds a quantity that does not enter $V - \mu$") is too strong. The in-phase part $P$ is cancelled, but the depth lines enter $V - \bar V$ in quadrature with amplitude $0.3$–$0.8$ of $P$'s. The quadrature of a smooth-coefficient Voronoi sum $\sum_n w(n) d_{\rm band}(n)\, e(2k\sqrt{nY})$ is the same sum with each line rotated by a constant phase, so Theorem H (the smooth half, via the divisor-problem bound) applies to it unchanged: the depth-line channel of $V$ is deterministically $\ll Y^{\theta + \varepsilon}$ once the response is shown to be of Voronoi type with smooth coefficients. The quantity that carries the fluctuation is $V - \mu = R_{\rm depth} + R_{\rm shift}$ with $R_{\rm depth} \approx 0.37\,\mathcal H[P] + (\text{in-phase residual})$ at periods 300–1000 (about a third to a half of $\mathrm{Var}\,V$ at $10^8$) and $R_{\rm shift}$ the part at periods above 1000 (42 % of the power), which comes from the small-$n$ directions ($n < 100$ at $10^8$, $\lambda < 0.2$, edge probability near 1, no depth-phase fluctuation) through their shifts: this part is not of Voronoi type.
2. The slope $-1$ is not an identity of the hull; it is a statistical statement (equidistribution of the non-edge depth phases over each Farey interval) that holds to $\pm 0.06$ at $10^8$; whether it tends to exactly $-1$ is not decided by these data ($-0.92 \pm 0.06$, $-0.97 \pm 0.11$, $-1.03$).
3. Open and sharp: derive the quadrature response. Candidate: the response of $V$ to the depth phase of direction $v$ is $\partial_\varphi$ of a smooth functional of the chord lengths (the edge $x$-length $q(k - 1)$ grows with $W_0 \propto \sqrt{\varphi}$, and by the tiling identity a longer edge removes neighbours), which for a sawtooth profile is its quadrature. A test: regress $V - \bar V$ on $\sum_v (\partial_\varphi f_v)(\varphi_v)$ computed from the model.

Labels: section 1 computed (registered); section 2 computed (exploratory, unregistered); section 3 proved and checked; section 4 derived (1, 2) and open (3).

Files: `PREDICTION.txt`, `REGISTERED.sha256`, `ha.py`, `ha_1e8.log`, `ha_1e9.log`, `ha_100000000_200_2027.json`, `ha_1000000000_100_2027.json`, `hb.py`, `hb_*_512.json` (four chunks), `fft.py`, `fft.log`, `fft_summary.json`, `quad.py`, `quad.log`, `quad.json`, `hd_check.py`, `hd_check.log`, `hullmodel.py` (copy of h120).
