# gapH41: the average vertex theorem for dilates of a smooth convex body, written out (loops 414-421)

Object. $K \subset \mathbb{R}^2$ compact, strictly convex, $\partial K$ of class $C^3$ with curvature $\kappa > 0$. For real $r$ let
$P_r = \operatorname{conv}(rK \cap \mathbb{Z}^2)$ and $f_0(r)$ its number of vertices. $\Omega(K) = \int_{\partial K} \kappa^{1/3}\, ds$ is the
affine perimeter. $I = \int_0^\infty \lambda^{-1/3} P_{\mathrm{edge}}(\lambda)\, d\lambda$ with $P_{\mathrm{edge}}$ defined in Lemma 2 (the rotation-phase
edge probability of h30/h36; h42 computed it exactly as a union-of-arcs measure: $I = 2.712520 \pm 0.000010$, $2I/\pi^2 = 0.54967$).

**Theorem (real-radius average).** Let $H = H(R) \to \infty$ with $H = o(R^{1/3})$. Then, under Hypothesis S below (which holds
unconditionally when $K$ is a disc),
$$\lim_{R\to\infty} \frac{1}{H}\int_R^{R+H} r^{-2/3} f_0(r)\, dr \;=\; \frac{2I}{\pi^2}\, \Omega(K).$$
For the disc of radius 1, $\Omega = 2\pi$ and the limit is $4I/\pi = 3.45368$ (h40 measured $3.4503 \pm 0.005$ at real radii; Balog and
Deshouillers' published limit for the disc, which averages over integer radii, is $3.453\ldots$ as quoted in Barany's lecture notes: every quoted digit agrees).

Checks: `lemmas_check.py` (Lemmas 1, 2, 4, 7 on three discs), `riemann_check.py` (Lemma 3). Outputs in `out_*.txt`, `riemann_out.txt`.

## Notation

For a primitive $v = (p', -q) \in \mathbb{Z}^2$ put $t = |v|$, $t^2 = p'^2 + q^2$, $w = (q, p')$ (so $\langle v, w\rangle = 0$, $|w| = t$), and
fix $e \in \mathbb{Z}^2$ with $\langle e, v\rangle = 1$. The lattice lines orthogonal to $v$ are $L_m = \{x : \langle x, v\rangle = m\}$,
$m \in \mathbb{Z}$, at Euclidean spacing $1/t$, and $L_m \cap \mathbb{Z}^2 = \{me + kw : k \in \mathbb{Z}\}$, points at spacing $t$ along the line.
Let $h(v) = \max_{x \in K}\langle x, v\rangle$ (support function, 1-homogeneous), $x_v$ the support point, $\kappa_v$ the curvature of
$\partial K$ at $x_v$, and $N_v = \langle e, w\rangle$.

Identity (Lagrange): $N_v^2 + 1 = \langle e, w\rangle^2 + \langle e, v\rangle^2 = |e|^2 t^2$, so $N_v^2 \equiv -1 \pmod{t^2}$; also
$N_v q \equiv -p'$ and $N_v p' \equiv q \pmod{t^2}$. Changing $e$ by a multiple of $w$ changes $N_v$ by a multiple of $t^2$, so
$s_v := \{N_v / t^2\}$ depends on $v$ alone. (`lemmas_check.py`: the congruence holds for all 6880 primitive $v$ with $t \le 60$.)

For the dilate $rK$ and the direction $v$: $G_v(r) = r\,h(v)$ is the support value, $m_0 = \lfloor G_v(r) \rfloor$,
$\varphi = \{G_v(r)\} \in [0,1)$, $\lambda_v(r) = \kappa_v t^3 / r$, $\tau_v = \langle x_v, w\rangle / t^2$ (so $|\tau_v| \le \max_{x\in K}|x| / t$), and
$$\theta_0 = \{ m_0 N_v / t^2 - r\tau_v \}, \qquad \theta_j = \theta_0 - j s_v \pmod 1 .$$

## Lemma 1 (edge criterion; proved, exact)

A primitive $v$ is the outward normal of an edge of $P_r$ if and only if the lattice line $L_{m^*}$ with
$m^* = \max\{\langle x, v\rangle : x \in rK \cap \mathbb{Z}^2\}$ contains at least two points of $rK \cap \mathbb{Z}^2$. Hence
$$f_0(r) = \#\{v \text{ primitive} : |L_{m^*(v)} \cap rK \cap \mathbb{Z}^2| \ge 2\}.$$
Proof. An edge of a convex polygon is a supporting line meeting it in a segment, i.e. in at least two of its points; conversely a supporting
line through two points of the set is an edge. Distinct edges have distinct outward normals, and the number of vertices of a polygon equals
the number of edges. $\square$ (Check: on the discs $S = 4000037, 4000039, 99999991$ every hull edge satisfies the criterion, $560/560$ and
$1600/1600$, and no criterion-positive primitive $v$ with $t \le 60$ is missing from the hull, $0$ of $6880$.)

## Lemma 2 (lattice-line geometry; proved with explicit error)

Let $m = m_0 - j$, $j \ge 0$. The points of $L_m \cap \mathbb{Z}^2$, in the along-line coordinate $u = \langle x, w\rangle / t^2$ (unit = lattice
spacing $t$) measured from the foot of $x_v$ ($u(r x_v) = r\tau_v$), are at $u \in \theta_j + \mathbb{Z}$ with $\theta_j$ as above.
Proof: $u(me + kw) = mN_v/t^2 + k$ and $m N_v / t^2 = m_0 N_v / t^2 - j N_v / t^2$. $\square$ (Check: phase recursion failures $0$.)

The chord $L_m \cap rK$ is, in the coordinate $u$, an open interval of width
$$W_j = 2\sqrt{\frac{2(j + \varphi)}{\lambda_v(r)}}\,\bigl(1 + O(t/r)\bigr), \qquad \text{centred at } u = r\tau_v + O\bigl((j+\varphi)/t^2\bigr),$$
where the $O$ constants depend on $K$ only. Proof: the chord lies at depth $d = (j+\varphi)/t$ below the support line of $rK$; $rK$ has
curvature $\kappa_v / r$ at $r x_v$ and $\partial(rK)$ is $C^3$, so by Taylor the chord has half-length $\ell = \sqrt{2 d r / \kappa_v}\,(1 + O(\ell/r))$;
in units $t$ this is $\sqrt{2dr/\kappa_v}/t = \sqrt{2(j+\varphi)/\lambda_v}$, and since $\ell \asymp t\,W_j$ with $W_j \asymp 1$ on the lines that
matter, the relative error is $O(t/r)$. The centre of the chord sits above the foot of $x_v$ up to the third-order term, $O(\ell^2/r)$ in length,
i.e. $O(\ell^2/(rt)) = O((j+\varphi)/t^2)$ in units $t$. $\square$
For the disc this is exact algebra: $W_j^2 = 8(j+\varphi)/\lambda - 4(j+\varphi)^2/t^4$ and the centre is exactly $0$ (`lemmas_check.py`
compares the exact lattice count on every line $j \le \lambda/8 + 4$ with $\#\{k : |\theta_j + k| < W_j/2\}$: $0$ mismatches on the two discs
with no lattice point on the circle; on $S = 4000037$, which has $r_2(S) = 4$ points on the circle, all $232$ mismatches are lines through such
a point, where the open-disc model and the closed-disc count differ by construction).

Consequence (finite depth). If $W_j > 1$ the line holds a lattice point; $W_j > 1$ as soon as $j + \varphi > \lambda_v/8$ (up to the
$O(t/r)$ factor). So $m^* = m_0 - j^*$ with $0 \le j^* \le \lfloor \lambda_v / 8 \rfloor + 1$: the criterion of Lemma 1 examines a bounded
number of lines, $J(\lambda) = \lfloor \lambda/8 \rfloor + 2$.

Definition. For $\lambda > 0$, $s \in [0,1)$ and $(\varphi, \theta_0) \in [0,1)^2$ let $E(\lambda, s; \varphi, \theta_0) = 1$ if the first
$j \le J(\lambda)$ with $\#\{k : |\theta_0 - js + k| < \sqrt{2(j+\varphi)/\lambda}\} \ge 1$ has that count $\ge 2$, else $0$. Put
$P^{(s)}(\lambda) = \int_{[0,1)^2} E\, d\varphi\, d\theta_0$ and $P_{\mathrm{edge}}(\lambda) = \int_0^1 P^{(s)}(\lambda)\, ds$.
(h30: $P_{\mathrm{edge}}(\lambda) = 1 - \lambda/4$ for $\lambda \le 2$, proved inside this definition.) By Lemma 2, for every $v$ and $r$,
$$\mathbf 1[v \text{ is an edge normal of } P_r] = E(\lambda_v(r), s_v; \varphi, \theta_0) \quad\text{unless some } \theta_j + k \text{ lies within } O(t/r) \text{ of } \pm W_j/2 \text{ or the centre shift } O(\lambda/t^2) \text{ matters,}$$
events that occupy a set of $(\varphi, \theta_0)$ of measure $O(J(\lambda)\,(t/r + \lambda/t^2))$.

## Lemma 3 (Riemann-sum equidistribution for one direction; proved)

Fix $v$ with $t \ge 2$ and let $r$ be uniform on $[R, R+H]$. The pair $(\varphi, \theta_0)$ has two-dimensional discrepancy
$$D_v \ll \frac{1}{t} + \frac{\log t}{H} + \frac{H}{t} + \frac{1}{H\,h(v)} ,$$
with an absolute implied constant times a constant of $K$. In particular $D_v \to 0$ uniformly over $t \in [T, R^{1/3}T']$ when
$\log T' R^{1/3} \ll H \ll T$, which the hypotheses $H \to \infty$, $H = o(R^{1/3})$ provide for $t \asymp R^{1/3}$ (the edge directions, Lemma 6).

Proof. (i) $G = r h(v)$ runs linearly over an interval of length $H h(v) \asymp H t$; $m_0 = \lfloor G \rfloor$ takes $M = H h(v) + O(1)$
consecutive integer values, and conditional on $m_0$ the fractional part $\varphi$ is exactly uniform on $[0,1)$ (except for the two boundary
cells, weight $O(1/M)$). So $\varphi$ is independent of $m_0$ up to $O(1/M)$.
(ii) The drift term: $r\tau_v$ changes by $H|\tau_v| \ll H/t$ over the window, so $\theta_0 = \{m_0 N_v/t^2 - c\} + O(H/t)$ with a constant $c$.
(iii) The sequence $\{m_0 N_v / t^2\}$, $m_0$ over $M$ consecutive integers, has discrepancy $\ll 1/t + (\log t)/H$. By Erdos-Turan with
$Q = \lfloor t/\sqrt 2 \rfloor$: $D \ll 1/Q + M^{-1}\sum_{h \le Q} \frac{1}{h\,\|h N_v/t^2\|}$. Lemma 4 gives $\|h N_v / t^2\| \ge 1/(\sqrt 2\, t)$
for $1 \le h \le t/\sqrt 2$, so the sum is $\ll t \log t$ and $D \ll 1/t + t\log t / M \ll 1/t + \log t / H$ (as $M \asymp Ht$).
(iv) A product of an exactly uniform coordinate with a sequence of discrepancy $D$ has two-dimensional discrepancy $\ll D$; the $O(H/t)$
perturbation of (ii) adds $O(H/t)$. $\square$
(`riemann_check.py`, disc, $R = 10^5$, $20000$ samples: for $t = 25.5, 59.9, 148.5, 354.4$ and $H = 5, 50, 500$ the measured
two-dimensional discrepancy is $0.006$-$0.018$, at the sampling floor $\approx 0.007$ for $H \ge 50$, and the correlation of $\varphi$ with
$\theta_0$ is $|\rho| \le 0.015$; the bound $1/t + \log t/H$ is $0.015$-$0.12$ there.)

## Lemma 4 (Diophantine property of the square root of $-1$; proved)

If $N^2 \equiv -1 \pmod{n}$ with $n = t^2$ then $\|hN/n\| \ge 1/(\sqrt 2\, t)$ for $1 \le h \le t/\sqrt 2$.
Proof. Let $x \equiv hN \pmod n$ with $|x| \le n/2$. Then $h^2 + x^2 \equiv h^2(1 + N^2) \equiv 0 \pmod n$ and $h^2 + x^2 > 0$, so
$h^2 + x^2 \ge n = t^2$ and $x^2 \ge t^2 - h^2 \ge t^2/2$, i.e. $|x| \ge t/\sqrt 2$ and $\|hN/n\| = |x|/n \ge 1/(\sqrt 2\, t)$. $\square$
(Check: $0$ violations in $191180$ pairs $(h, v)$, $t \le 60$, at each of the three discs.)

## Lemma 5 (distribution of the shift $s_v$ over directions)

Let $\Sigma$ be an arc of directions and $T \to \infty$. Over primitive $v$ with $v/|v| \in \Sigma$ and $t \in [T, 2T]$, the shifts
$s_v = \{N_v/t^2\}$ are equidistributed on $[0,1)$.

Status. The map $v \mapsto (t^2, N_v \bmod t^2)$ sends the primitive vectors with $|v|^2 = n$ four-to-one onto the roots of
$\nu^2 \equiv -1 \pmod n$ (classical: $\nu \equiv -p'q^{-1}$, one root per primitive representation up to the four sign/order
symmetries). For the FULL circle of directions ($\Sigma = S^1$) the lemma is therefore Hooley's theorem on the equidistribution of roots
of $\nu^2 \equiv -1 \pmod n$, $n \le X$ (C. Hooley, Acta Math. 110, 1964; Weyl sums over $n \le X$ bounded by Kloosterman sums), applied to
$n \in [T^2, 4T^2]$: PROVED (classical). For a proper arc $\Sigma$ the statement is **Hypothesis S**: the same Weyl sums with the sector
condition on $(q, p')$. It is expected to follow from Hooley's method (the sector is a smooth condition on the Gaussian integer $q + ip'$,
detectable by finitely many Hecke characters of $\mathbb{Z}[i]$, each of which rides along in the Kloosterman-sum bound), but we have not located
it in print and do not prove it here. Nothing else in the proof depends on $\Sigma$.

## Lemma 6 (direction counting and the two tails; proved)

(a) For an arc $\Sigma$ of angular length $|\Sigma|$ and $0 < \lambda_1 < \lambda_2$, writing $\kappa$ for the curvature at the direction
$\sigma$ (continuous in $\sigma$), the number of primitive $v$ with $v/|v| \in \Sigma$ and $\lambda_v(r) \in [\lambda_1, \lambda_2]$ is
$$\frac{6}{\pi^2}\int_\Sigma \int_{\lambda_1}^{\lambda_2} \frac{1}{3}\Bigl(\frac{r}{\kappa(\sigma)}\Bigr)^{2/3} \lambda^{-1/3}\, d\lambda\, d\sigma
\;+\; O\bigl(r^{1/3}\log r\bigr),$$
by Moebius inversion on the annular sector $\{t \in [(\lambda_1 r/\kappa)^{1/3}, (\lambda_2 r/\kappa)^{1/3}]\}$ (primitive points in a region
of area $A$ and perimeter $L$: $(6/\pi^2)A + O(L\log L)$), using $t\,dt = \tfrac13 (r/\kappa)^{2/3}\lambda^{-1/3} d\lambda$.
(b) Tail $\lambda \ge \Lambda$: an edge with normal $v$ has two lattice points on one line at distance $\ge t$, so its length is $\ge t$, and
the edges have total length $\le$ perimeter$(P_r) \le r\,L(K)$. Edges with $\lambda_v \ge \Lambda$ have $t \ge (\Lambda r/\kappa_{\max})^{1/3}$,
so there are at most $r L(K)\,(\kappa_{\max}/\Lambda r)^{1/3} = L(K)\kappa_{\max}^{1/3}\, \Lambda^{-1/3}\, r^{2/3}$ of them: a contribution
$\ll \Lambda^{-1/3}$ to $r^{-2/3} f_0$, uniformly in $r$. (`lemmas_check.py`: total edge length $62831.6 \le 62831.9$ at $r = 10^4$; edges with
$t \ge 40$: $88$ against the bound $1571$.)
(c) Tail $\lambda \le \varepsilon$: the number of primitive $v$ with $t \le (\varepsilon r/\kappa_{\min})^{1/3}$ is $\ll (\varepsilon r)^{2/3}$,
a contribution $\ll \varepsilon^{2/3}$ to $r^{-2/3} f_0$.
(d) The integrals converge: $\int_0^\varepsilon \lambda^{-1/3} d\lambda \ll \varepsilon^{2/3}$ and, by the same length argument applied inside
the model, $\int_\Lambda^\infty \lambda^{-1/3} P_{\mathrm{edge}} \ll \Lambda^{-1/3}$ (h42 finds the sharper $P_{\mathrm{edge}} \sim 8/(3\lambda^2)$). $\square$

## Proof of the Theorem

Fix $\varepsilon, \Lambda$ and a partition of $S^1$ into arcs $\Sigma_i$ on which $\kappa$ varies by a factor $1 + \eta$. By Lemma 1,
$f_0(r) = \sum_v \mathbf 1[v \text{ edge normal}]$. Drop the directions with $\lambda_v \notin [\varepsilon, \Lambda]$: by Lemma 6(b, c) this
changes $r^{-2/3} f_0$ by $O(\varepsilon^{2/3} + \Lambda^{-1/3})$, uniformly in $r$. For the remaining $v$, $t \asymp (r/\kappa)^{1/3}$ and
$\lambda_v(r)$ varies by the factor $1 + O(H/R)$ over $[R, R+H]$: treat it as the constant $\lambda_v(R)$ at the cost of a threshold
perturbation, absorbed as in Lemma 2. Exchange the $r$-average with the sum over $v$ (a finite sum, $\ll R^{2/3}$ terms):
$$\frac1H \int_R^{R+H} f_0(r)\, dr = \sum_v \frac1H\int_R^{R+H} E(\lambda_v, s_v; \varphi(r), \theta_0(r))\, dr + O(\ldots).$$
For each $v$, $E$ is a bounded function of $(\varphi, \theta_0)$ whose discontinuity set is a finite union of smooth curves
(finitely many thresholds $|\theta_0 - js_v + k| = W_j/2$, $j \le J(\Lambda)$), so it is Riemann-integrable and Lemma 3 gives
$$\frac1H\int_R^{R+H} E\, dr = P^{(s_v)}(\lambda_v) + O\bigl(D_v + J(\Lambda)(t/R + \Lambda/t^2)\bigr),$$
with $D_v \ll R^{-1/3} + (\log R)/H + H R^{-1/3} = o(1)$ uniformly over these $v$ (Lemma 3 with $t \asymp R^{1/3}$). Summing over $v$ in a
fixed arc $\Sigma_i$ and a $\lambda$-cell $[\lambda, \lambda + d\lambda]$: the number of terms is given by Lemma 6(a), and by Lemma 5
(Hooley for the disc; Hypothesis S otherwise) the average of $P^{(s_v)}(\lambda)$ over them tends to $\int_0^1 P^{(s)}(\lambda)\,ds =
P_{\mathrm{edge}}(\lambda)$, since $P^{(s)}(\lambda)$ is bounded and continuous in $s$ off a finite set (its discontinuities in $s$ come from the
finitely many thresholds at which $\theta_0 - js$ hits an endpoint for a set of $(\varphi, \theta_0)$ of positive measure, which happens
only at rational $s$ with denominator $\le J(\Lambda)$). Hence
$$\frac1H\int_R^{R+H} r^{-2/3} f_0(r)\, dr = \frac{6}{\pi^2}\cdot\frac13 \sum_i \int_{\Sigma_i} \kappa(\sigma)^{-2/3}\, d\sigma
\int_\varepsilon^\Lambda \lambda^{-1/3} P_{\mathrm{edge}}(\lambda)\, d\lambda \;(1 + O(\eta)) + O(\varepsilon^{2/3} + \Lambda^{-1/3}) + o(1).$$
Let $R \to \infty$, then $\eta \to 0$, $\varepsilon \to 0$, $\Lambda \to \infty$. With $d\sigma = \kappa\, ds$ (angle against arclength),
$\int_{S^1} \kappa^{-2/3}\, d\sigma = \int_{\partial K} \kappa^{1/3}\, ds = \Omega(K)$, and the limit is $(2/\pi^2)\, I\, \Omega(K)$. $\square$

## What is proved, what is not

| step | status |
|---|---|
| Lemma 1 edge criterion, $f_0$ = number of edge normals | proved, exact (no band ends for a closed curve) |
| Lemma 2 phases $\theta_j = \theta_0 - j s_v$, widths $W_j$, finite depth $J(\lambda)$ | proved; disc exact, general $K$ with $O(t/r)$ |
| Lemma 3 Riemann-sum equidistribution per direction | proved; needs $\log R \ll H \ll R^{1/3}$ |
| Lemma 4 $\|hN/t^2\| \ge 1/(\sqrt 2 t)$ | proved (two lines) |
| Lemma 5 shifts equidistributed, full circle | classical (Hooley 1964) |
| Lemma 5 shifts equidistributed in a sector (Hypothesis S) | not proved here; expected from Hooley's method |
| Lemma 6 counting and both tails | proved, deterministic (length argument for the tail) |
| Theorem for the disc, real radii | proved modulo the routine assembly above |
| Theorem for general $C^3$ strictly convex $K$ | conditional on Hypothesis S |
| Integer radii (Balog-Deshouillers' setting) | not covered: $\{r\,t\}$ over integers $r$ needs Weyl sums, not a Riemann sum |
| Value of the constant, $2I/\pi^2 = 0.54967$, $I = 2.712520$ | computed exactly to six digits (h42 union-of-arcs quadrature); the $\lambda \le 2$ part is closed |

Honest points. (1) The weakest link for general $K$ is Hypothesis S; for the disc nothing is missing but routine bookkeeping. (2) The
average is over REAL radii; whether the integer-radius limit of Balog-Deshouillers equals the same constant is a separate question
(their $3.453\ldots$ against our $3.45368$ agree in every quoted digit, which is strong evidence that the integer-radius and real-radius
limits coincide, as one expects when $\{r t\}$ is equidistributed over integers $r$ for every non-Pythagorean $t$). (3) $I$ is known to six digits
(h42) but has no closed form beyond the $\lambda \le 2$ piece $1.904881$. (4) The hyperbola case (h36, h39) has
band ends and a one-sided band, so its average theorem carries extra end lemmas; its mechanism (all $r$-dependence through one slowly
varying support value) is the same.

Classical: Lemma 1, Moebius counting, Erdos-Turan, Hooley's theorem, the length bound idea (Andrews, Balog-Barany). Ours: the explicit
lattice-line phase structure with $s_v = N_v/t^2$ and $N_v^2 \equiv -1$, the Diophantine Lemma 4 and its use for the real-radius average,
the deterministic tail bounds, the reduction of the general-curve constant to Hypothesis S, and the constant $2I/\pi^2$ itself.
