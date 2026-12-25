# gapH46: the average vertex theorem at integer radii (loops 444-447)

Question. PROOF.md (h41) proves the disc theorem $\frac1H\int_R^{R+H} r^{-2/3} f_0(r)\,dr \to 4I/\pi$ for the average
over REAL radii. Does the same hold for integer radii $r \in \{R, \dots, R+H-1\}$, and for the parametrisation
$x^2 + y^2 \le N$ with integer $N$? Which residue period is needed, what replaces Lemma 3 (Riemann sum), and for which
$H$-range can it be proved? Notation as in PROOF.md: $v = (p', -q)$ primitive, $t = |v|$, $n = t^2$, $w = (q, p')$,
$e$ with $\langle e, v\rangle = 1$, $N_v = \langle e, w\rangle \bmod n$ ($N_v^2 \equiv -1$), $s_v = N_v/n \in [0,1)$,
$\varphi = \{r t\}$, $m_0 = \lfloor r t\rfloor$, $\theta_0 = \{m_0 N_v/n\}$, $\lambda_v(r) = t^3/r$.

Note on the source. Barany's lecture notes (sec. 21, our copy `references/web/barany_lecture_notes_2008.txt` line 2301) say
only "the limit of the average of $r^{-2/3} f_0(P_r)$ on an interval $[R, R+H]$ ... ($H$ must be large)". That is
consistent with a real-radius average; PROOF.md's remark that Balog-Deshouillers average over integer radii is not
supported by the quote. We have not seen the paper.

## 1. The exact reduction for integer radii (derived, checked)

For the disc $\tau_v = 0$, so $\theta_0 = \{m_0 N_v/n\} = \{s_v m_0\}$. With $m_0 = rt - \varphi$:
$$\theta_0 = \{ s_v (r t - \varphi) \} = \{ r N_v/t - s_v \varphi \}, \qquad \varphi = \{r t\}.$$
Hence for integer $r$ the phase pair is the image of the point $r\,\alpha_v$ of the two-dimensional Kronecker sequence with vector
$$\alpha_v = (t,\ N_v/t) \bmod 1 = (\sqrt n,\ s_v \sqrt n) \bmod 1$$
under the measure-preserving skew map $(u, w) \mapsto (u, w - s_v u)$. Closed form (from $e = (\bar e, j_e)$ with
$\bar e = p'^{-1} \bmod q$, $j_e = (\bar e p' - 1)/q$): $N_v/t = (\bar e\, t - p'/t)/q = \langle e, w\rangle/|w|$, the Euclidean
offset of the lattice point $e$ along the first lattice line.

Period needed. The residue that matters is $m_0 \bmod n$ (through $\theta_0 = \{m_0 N_v/n\}$), period $n = t^2 \asymp R^{2/3}$.
A step $r \to r+1$ moves $m_0$ by $t$ and $\theta_0$ by $N_v/t = s_v\sqrt n$ (mod 1): integer radii probe the root
$s_v$ of $-1 \bmod n$ at the scale $n^{-1/2}$, real radii only at scale $1$ (Lemma 5, fixed frequency $h$). This is the whole
difference.

Why Lemma 3 fails. Lemma 3 used (i) $\varphi$ exactly uniform and independent of $m_0$ (true for real $r$: each $m_0$ is
hit by an interval of $r$ of length $1/t$), and (ii) $m_0$ running over $Ht$ consecutive integers so that $\{m_0 N_v/n\}$
equidistributes by Lemma 4. For integer $r$ there is one $r$ per hit $m_0$ (no uniform $\varphi$) and the $m_0$ are spaced
$t$ apart (no consecutive run). What is left is the Diophantine behaviour of $\alpha_v$ at level $H$.

The brief's suggestion "$H \gg R^{1/3}$ because $m_0$ then covers all residues mod $n$" does not work: covering is not
equidistribution at the resolution of the test function. The function $r \mapsto E$ is, for fixed $v$, a function of the
single circle variable $z_r = \{r/t\}$ with $\asymp nJ$ pieces, and Koksma with the Erdos-Turan bound
$D_H(1/\sqrt n) \ll 1/n + \sqrt n (\log n)^2/H$ needs $H \gg n t (\log n)^2 = (\log n)^2\, r/\lambda_v(r)$, more than the
$O(r/\varepsilon)$ radii during which a direction has $\lambda_v(r) \in [\varepsilon, \Lambda]$. So no $H$-range is reachable
by Koksma per direction, and the Cesaro mean over $r \le X$ is not reachable either (the directions with $t^3 \asymp X$ carry the
main term and get only $O(X)$ radii).

## 2. The mean Erdos-Turan lemma and what it needs (proved for one component, open for the others)

Erdos-Turan-Koksma for the Kronecker sequence $r\alpha_v$, $r \in [R, R+H)$, against the bounded-variation indicator $E$
(discontinuities on finitely many smooth curves): for every $Q$,
$$\Bigl|\frac1H\sum_r E(\ldots) - P^{(s_v)}(\lambda_v)\Bigr| \ll \frac1Q + \sum_{0 < |k|_\infty \le Q} \frac{1}{r(k)}\,
\min\Bigl(1, \frac{1}{H\,\|k_1 t + k_2 N_v/t\|}\Bigr), \qquad r(k) = \max(1,|k_1|)\max(1,|k_2|).$$
Averaged over the directions of a shell this is controlled by
$$M_H(k) = \frac{1}{\#v}\sum_{|v| \in [T, 2T]} \min\Bigl(1, \frac{1}{H\|k\cdot\alpha_v\|}\Bigr),$$
and by Koksma on the function $g(x) = \min(1, 1/(H\|x\|))$ (mean $(2 + 2\log H)/H$, variation $\ll H$):
$M_H(k) \le (2+2\log H)/H + 4 D_T(k)$, where $D_T(k)$ is the discrepancy over $v$ of $\{k\cdot\alpha_v\}$, i.e. of
$\{(k_1 n + k_2 N_v)/\sqrt n\}$. Its Weyl sums are
$$W(a, b) = \sum_{|v| \in [T,2T]\ \mathrm{primitive}} e\bigl(a\,|v| + b\,N_v/|v|\bigr), \qquad (a,b) = m(k_1, k_2).$$

Mean Erdos-Turan lemma (statement). For fixed $k \ne 0$: $M_H(k) \to 0$ as $T \to \infty$, $H \to \infty$ (any order),
provided $W(a,b) = o(T^2)$ for all fixed $(a,b) \ne 0$ ("Hypothesis M"); with $|W(a,b)| \ll (|a|+|b|)^c T^{3/2+\varepsilon}$
one gets $M_H(k) \ll (\log H)/H + H^{2+2c} T^{-1/2+\varepsilon}$ (cut the Fourier series of $g$ at $|m| \le H^2$).

Status by component.
* $b = 0$ (pure $\varphi$): $W(a, 0) = \sum_v e(a|v|)$ is the lattice-point exponential sum of the annulus; van der Corput's
  second-derivative test ($f'' \asymp a/T$ along rows) gives $|W(a,0)| \ll (\sqrt a + 1)\,T^{3/2}\log T$ after Moebius
  inversion: PROVED (classical). Numerically $|W(1,0)|/T^{3/2}$ is $0.57$-$0.60$ for $T = 50 \ldots 400$ (`weyl_check.json`).
* $a = 0$ (pure $\theta$): $W(0,b) = \sum_v e(b\, s_v \sqrt n)$ asks for equidistribution of the roots $s_v = N_v/n$ at
  the frequency $b\sqrt n$. Hooley's method (Kloosterman sums, $\sum_{n \le X}\sum_\nu e(h\nu/n) \ll_h X^{3/4+\varepsilon}$)
  and the modular-hyperbola Weil bound need the frequency $\ll n^{1/2 - \varepsilon}$; at frequency $\asymp \sqrt n$ they give
  nothing. In the closed form, $W(0,b) = \sum_q \sum_{p'} e\bigl(b\,\bar e\,\sqrt{1 + (p'/q)^2}\bigr)\,e(-b p'/(q t))$ with
  $\bar e = p'^{-1} \bmod q$: a sum over the modular hyperbola $p'\bar e \equiv 1 \pmod q$ of a test function with
  $\asymp b q$ oscillations in $\bar e$, beyond the Weil range ($\ll \sqrt q$). The earlier guess in the brief that Weil
  handles this component was wrong: it treated the coefficient of $\bar e/q$ as $b t/q \asymp b$, but it is $b t \asymp bT$.
  OPEN. For the near-axis directions ($q \ll T^{2/5}$) the expansion $\{N_v/t\} \approx \bar e q/(2p') + q/(2p'^2)$ reduces
  it to ordinary Kloosterman sums: proved there, a negligible set.
* $ab \ne 0$ (mixed): a Kloosterman-type sum twisted by $e(a\sqrt{q^2 + p'^2})$, OPEN for the same reason. A route through
  the Kuznetsov formula (sum over the modulus $q$ with the weight $e(\sqrt{a^2 q^2 - m^2}) = e(aq)\,e(-m^2/(2aq) - \ldots)$,
  where $e(aq) = 1$) is sketched in the fork log but not carried out.
* Numerically all nine $(a,b)$ tested have $|W(a,b)| \asymp T^{3/2}$ (ratios $|W|/\sqrt{\#v}$ grow like $T^{1/2}$ from
  $T = 50$ to $400$, `weyl_check.json`), i.e. the same saving $T^{1/2}$ as the proved pure-$\varphi$ case, and
  $M_H(k)$ sits at the Koksma level $(2 + 2\log H)/H$ for $H = 60, 600$ and five $k$ ($0.16$-$0.19$ against $0.170$;
  $0.027$-$0.049$ against $0.025$). Hypothesis M is COMPUTED, not proved. Exact symmetry $W(a,b) = W(a+b, -b)$ (from
  $N_{-v} = n - N_v$) holds to machine precision.

## 3. H-range of the integer-radius theorem

Conditional theorem. Under Hypothesis M with polynomial dependence on $(a,b)$, the integer-radius average
$\frac1H\sum_{R \le r < R+H} r^{-2/3} f_0(r)$ tends to $4I/\pi$ for every $H = H(R) \to \infty$ with $H \le R^{\delta}$,
$\delta = \delta(c) > 0$ (the ETK step above replaces Lemma 3; Lemmas 1, 2, 4, 5, 6 and the assembly are unchanged;
Lemma 5 is still Hooley at fixed frequency, the fine scale enters only through Hypothesis M). Unconditionally no $H$-range
is proved, not even $H \ge R$ (section 1). The version with $H \ge R^{1/3+\varepsilon}$ asked for in the brief is not
provable by our method and, by section 4, $H \gg R^{1/3}(\log R)^2$ is exactly the scale at which the resonant family
of section 4 starts to unfreeze, so the guess has content but as a convergence-rate statement, not as a proof threshold.

$N$-parametrisation (integer $N$, radius $\sqrt N$): $G = \sqrt{N n}$ moves by $t/(2\sqrt N) \asymp R^{-2/3} \ll 1$ per
step, so the Riemann sum of Lemma 3 is replaced by a sum with mesh $t/(2r)$: $\varphi$ is uniform to $O(t/r)$ per
cell, $m_0$ runs through consecutive integers, Lemma 4 applies, nothing freezes (also for Pythagorean $t$, since
$\{t\sqrt N\}$ moves). The real-radius theorem transfers verbatim with window $H_N \in [R^{1+\varepsilon}, R^{2-\varepsilon}]$,
i.e. $H_N \in [N_0^{1/2+\varepsilon}, N_0^{1-\varepsilon}]$: PROVED modulo the same assembly as PROOF.md. (h40 measured the
$N$-average $3.4488 \pm 0.0033$ at $R = 10^4$.)

## 4. What is special at integer radii: frozen directions (derived, checked on the hull)

(a) Pythagorean directions ($t \in \mathbb Z$, density $4/\pi$ per unit $t$ among primitive vectors against $12t/\pi$,
fraction $1/(3t)$; checked: $260$ against $4T/\pi + 4 = 258.6$ at $T = 200$): $\varphi = \{rt\} = 0$ for every integer $r$,
$\theta_0 = \{r N_v/t\}$ runs over the grid $\frac1t\mathbb Z$. Edge probability at $\varphi = 0$: $P_0(\lambda) = 1$ for
$\lambda \le 2$ (the tangent line is empty, the next line has width $\sqrt{8/\lambda} \ge 2$) against $P_{\mathrm{edge}} = 1 - \lambda/4$;
$P_0 = \sqrt{8/\lambda} - 1$ on $[2, 8]$; Monte Carlo table in `model_frozen_table.txt`. When $t \mid r$ the grid point
$\theta_0 = 0$ is a lattice point on the circle, the tangent line holds exactly one point and $E = 0$ (fraction $1/t$ of
the radii). Predicted and measured: $A = \int \lambda^{-2/3} P_{\mathrm{edge}} = 3.828$, $B = \int \lambda^{-2/3} P_0 = 4.740$;
Pythagorean edges per radius in $r^{-2/3}$ units at $R = 2\cdot 10^4$: real $0.0590 \pm 0.0001$ against the prediction
$C\cdot A/(3I)\, R^{-1/3} = 0.0599$; integer $0.0625 \pm 0.0001$ against $0.0719$ predicted BEFORE separating the four
axis edges $t = 1$ (always edges at real radii, never at integer radii: $-4$ edges $= -0.0054$) and the eight new edges
of direction $(1, \pm\lfloor\sqrt{2r}\rfloor)$ at the axis points; without $t = 1$ the ratio integer/real is $1.17$ against
$1.20$ predicted. The window-scan class means (`window_scan.json`, $t \in [20, 160]$) show the Pythagorean excess
$+0.015, +0.012, +0.014, +0.009, +0.008$ at $R = 1, 1.5, 2, 3, 4 \cdot 10^4$, decreasing like $R^{-1/3}$ as predicted
($0.386\,R^{-1/3}(1 - 1/t)$: $0.017$ at $10^4$, $0.011$ at $4\cdot 10^4$).

(b) Resonant directions (new). Let $x = k_2 e_v + k_1 w_v$ ($|k| \le 2$, $k_2 \ne 0$): a lattice vector at height
$\langle x, v\rangle = k_2$ with $\langle x, w\rangle = k_1 n + k_2 N_v = A$. If $|x| = j$ is an INTEGER, i.e.
$(A^2 + k_2^2)/n = j^2$ (a solution of $A^2 - n j^2 = -k_2^2$ with $|A| < 3n$), then
$k\cdot\alpha_v = A/t = \pm\sqrt{j^2 - k_2^2/n} \equiv \mp k_2^2/(2jn) \pmod 1$, so $\|k\cdot\alpha_v\| \approx k_2^2/(2jn)
\asymp 10^{-5}$ at $T \approx 30$, and for every integer $r$
$$k_1\varphi_r + k_2\theta_r + k_2 s_v \varphi_r + \operatorname{sign}(A)\,\frac{k_2^2}{2\,|k_1 + k_2 s_v|\,\lambda_v(r)} \equiv 0 \pmod 1$$
(using $j = |k_1 + k_2 s_v|\, t\,(1 + O(1/n))$ and $r/(jn) = 1/(|k_1 + k_2 s_v|\lambda_v(r))$). Checked on all $2248$
resonant directions with $t \in [20, 160]$ at $r = 20000, 20001, 33333$: median residual $1.5\cdot 10^{-8}$, maximum
$2\cdot 10^{-3}$ (`slow_census.py`). So the phase pair of a resonant direction lies, at EVERY integer radius, on one fixed
line of the torus whose offset is a function of $(k, s_v, \lambda_v)$ only; the window average over $r$ equals the line
average $P_{\mathrm{res}}(\lambda, s, k)$, not $P^{(s)}(\lambda)$, until $H \gg 1/\|k\cdot\alpha_v\| \asymp jn \asymp T^3 \asymp R$.
Of the $2252$ directions with $\|k\cdot\alpha_v\| < 10^{-3}$ ($|k| \le 2$, $k_2 \ne 0$, excluding Pythagorean and
$\min(|q|,|p'|) \le 3$) all but $4$ are of this exact form: the "slow" class IS the integer-length class. Counting: for each
lattice vector $x$ of integer length $j \le 2T$ and each $k_2$, the $v$ with $\langle x, v\rangle = k_2$ and $|v| \in [T, 2T]$
number $\asymp T/j$, so the class has $\asymp T\sum_{j \le 2T} r_2(j^2)/j \asymp T(\log T)^2$ members among $\asymp T^2$
directions, fraction $(\log T)^2/T$ ($4.7\%$ at $t \in [20, 160]$, measured $2252/48072$). The Pythagorean class is the
case $k_2 = 0$, $x = w$. A single integer radius is the case "every $k$ frozen"; a window of $H$ radii unfreezes the
resonances with $\|k\cdot\alpha_v\| \gg 1/H$, i.e. $jn \ll H$; the frozen fraction is $\asymp T(\log T)^2/H$ for
$H \ll T^3$, which is where the brief's $R^{1/3}$ reappears as the scale $H \asymp T(\log T)^2$ at which the frozen fraction drops below one.

Measured bias of the resonant class (`window_scan.json`, model edge counts with the actual phases, exact by
`exact_check.py`: $0$ mismatches hull-against-model in $40 + 40$ radii apart from the $0.8$ per radius lattice points on
the circle and $8$ boundary cases in $2\cdot 40$ radii): integer minus real, in $r^{-2/3}$ units, $-0.022, -0.033, -0.034,
-0.020, -0.017$ at $R = 1, 1.5, 2, 3, 4\cdot 10^4$, i.e. $9$-$14\%$ of the class ($0.22$-$0.26$). Near-axis class:
$+0.018, -0.015, -0.008, -0.004, +0.006$ (no bias). Generic: $-0.006, -0.001, -0.013, -0.005, +0.002$ (no bias). The line
average $P_{\mathrm{res}}$ has not been computed from the model as a function of $(k, s, \lambda)$; that is the one piece
missing for a predicted (rather than measured) coefficient of the $R^{-1/3}(\log R)^2$ correction.

## 5. Registered test (PREDICTION.txt, sha `1cf9cfeb…`, 15:10:23 UTC, before any hull run) and outcome

$R = 20000$, $6000$ integer radii against $6000$ random real radii ($r = \sqrt S/4$, $S$ uniform) in the same range.

| quantity | predicted | measured | verdict |
|---|---|---|---|
| mean, real radii | $4I/\pi = 3.4537$ | $3.45383 \pm 0.00093$ | agrees to $0.004\%$ |
| mean, integer radii minus real (P3) | $+0.012 \pm 0.003$ | $-0.0234 \pm 0.0013$ | REFUTED (sign) |
| non-Pythagorean edges, integer minus real (P1) | $0 \pm 0.003$ | $-0.0268 \pm 0.0013$ | REFUTED |
| Pythagorean edges, real (P2) | $0.0599 \pm 10\%$ | $0.0590 \pm 0.0001$ | holds |
| Pythagorean edges, integer (P2) | $0.0719 \pm 10\%$ | $0.0625 \pm 0.0001$ | fails as stated; holds ($1.17$ vs $1.20$) once the $t = 1$ axis edges are separated |
| window sd ratio $H = 60$ (P4) | $< 1.3$ | not evaluated | - |

What the refutation taught: the Pythagorean freezing is real and has the predicted size, but it is only the $k_2 = 0$
member of the integer-length family of section 4(b); the other members outnumber it ($(\log T)^2/T$ against $1/(3T)$) and
carry a deficit. Integer radii at $R \le 4\cdot 10^4$ sit $0.1$-$0.9\%$ below the real-radius constant (window scan:
$-0.009, -0.032, -0.032, -0.019, -0.005$ with se $0.006$-$0.009$ per window of $100$ radii); h40's $3.4376$ at $R = 10^4$
was this effect, not noise.

## 6. Status table

| step | status |
|---|---|
| reduction of integer radii to the Kronecker vector $\alpha_v = (t, N_v/t)$, skew map, period $n$ | derived, exact, checked |
| mean Erdos-Turan lemma, pure $\varphi$ component ($W(a,0)$) | proved (van der Corput) |
| pure $\theta$ and mixed components ($W(a,b)$, $b \ne 0$): Hypothesis M | computed ($\asymp T^{3/2}$ for nine $(a,b)$, $T \le 400$), open |
| integer-radius theorem for $H \to \infty$, $H \le R^\delta$ | conditional on Hypothesis M |
| integer-radius theorem unconditionally, any $H$ (incl. Cesaro) | not reached (Koksma per direction cannot) |
| $N$-parametrisation theorem, $H_N \in [N_0^{1/2+\varepsilon}, N_0^{1-\varepsilon}]$ | proved modulo PROOF.md's assembly |
| frozen Pythagorean directions, $P_0(\lambda)$, density $4/\pi$, $1/t$ circle points | derived, checked on the hull |
| resonant (integer-length) family, frozen relation, fraction $(\log T)^2/T$ | derived, identity checked to $10^{-8}$ |
| sign and size of the integer-radius finite-size correction | measured ($-0.7\%$ at $2\cdot 10^4$), coefficient not derived |

Files: `model_frozen.py` (+ `.json`, `_table.txt`), `hull_dirs.py`, `res_20000_int_6000.json`, `res_20000_rnd_6000.json`,
`weyl_check.py` (+ `.json`), `edges_by_t.py` (+ `edges_by_t_20000.json`), `phases.py` (+ `phases_20000*.json`),
`diag_modes.py`, `exact_check.py` (+ `.json`), `window_scan.py` (+ `.json`, `.log`), `slow_census.py`,
`PREDICTION.txt`, `REGISTERED.sha256`.
