# gapH45: Hypothesis S (sector Hooley) is a theorem (loops 440-443)

Check: `check.py`, output `out_check.txt`.

## 1. Hypothesis S as stated in h41/PROOF.md

Quoted from PROOF.md, Lemma 5: "Let $\Sigma$ be an arc of directions and $T \to \infty$. Over primitive $v$ with $v/|v| \in \Sigma$ and
$t \in [T, 2T]$, the shifts $s_v = \{N_v/t^2\}$ are equidistributed on $[0,1)$." Status there: "For a proper arc $\Sigma$ the statement is
**Hypothesis S**: the same Weyl sums with the sector condition on $(q, p')$. It is expected to follow from Hooley's method (...) but we have
not located it in print and do not prove it here."

Precise form actually used in the proof of the Theorem (section "Proof of the Theorem"): for a fixed arc $\Sigma_i$ and a fixed
$\lambda$-cell, i.e. a fixed annular sector $A = \{v : v/|v| \in \Sigma, |v| \in [T, (1+\delta)T]\}$ with $|\Sigma|, \delta$ fixed as
$T \to \infty$, the unweighted average over primitive $v \in A$ of $F(s_v)$ tends to $\int_0^1 F(s)\,ds$ for every bounded $F$ continuous off
a finite set. Here $v = (p', -q)$ primitive, $n = t^2 = p'^2 + q^2$, $N_v$ is defined by $N_v q \equiv -p' \pmod n$ (so $N_v^2 \equiv -1$),
$s_v = \{N_v/n\}$. Nothing else about $\Sigma$ enters. Equidistribution for every fixed annular sector is exactly what is needed; a quantitative
discrepancy bound uniform in $|\Sigma|\delta \ge T^{-1/2+\varepsilon}$ is what we prove.

## 2. Reduction to the first octant (proved)

Write $a = -p'$, $b = q$, so $n = a^2 + b^2$, $\gcd(a, b) = 1$, and $\nu := N_v \equiv a\,\bar b \pmod n$ with $\bar b$ the inverse of $b$ mod
$n$. The dihedral group of the square acts on $(a, b)$ by $(a,b) \mapsto (b,a), (-a,b), (a,-b)$. Each generator sends $\nu$ to $-\nu \bmod n$:
for the swap, $(a\bar b)(b\bar a) = 1$ and $\nu^{-1} = -\nu$ since $\nu^2 = -1$; the sign changes are immediate. (`check.py` A': 0 failures.)
So each symmetry sends $s_v$ to $s_v$ or $1 - s_v$, which preserves equidistribution and discrepancy. An arbitrary arc $\Sigma$ is a finite
union of pieces each congruent to an arc inside the octant $\{0 < a \le b\}$ ($a, b \ge 1$). Hence it suffices to treat
$$A = \{(a, b) : a, b \ge 1,\ \gcd(a,b) = 1,\ \tan\theta_1 \le a/b < \tan\theta_2,\ T^2 \le a^2 + b^2 < T'^2\}, \qquad 0 \le \theta_1 < \theta_2 \le \pi/4 .$$
For each $b$ the admissible $a$ form an interval $I_b$ (intersection of the slope interval with $[\sqrt{T^2 - b^2}, \sqrt{T'^2 - b^2})$),
and $b \ge T/\sqrt 2$ throughout. The number of points is $|A| = \frac{6}{\pi^2}\cdot\frac{T'^2 - T^2}{2}(\theta_2 - \theta_1) + O(T\log T)$.

## 3. Reciprocity lemma (proved, exact)

**Lemma R.** Let $a, b \ge 1$ be coprime, $n = a^2 + b^2$, $\nu \equiv a\bar b \pmod n$. Let $\bar a^{(b)}$ be the inverse of $a$ modulo $b$
(and $0$ if $b = 1$). Then
$$\frac{\nu}{n} \equiv \frac{a}{b\,n} - \frac{\bar a^{(b)}}{b} \pmod 1 .$$
Proof. $\nu b \equiv a \pmod n$, so $\nu b = a + k n$ for an integer $k$, and $\nu/n = a/(bn) + k/b$. Reducing $\nu b - kn = a$ modulo $b$:
$-k n \equiv a \pmod b$. Since $n \equiv a^2 \pmod b$ and $\gcd(a,b) = 1$, $k \equiv -a\,\overline{a^2} \equiv -\bar a^{(b)} \pmod b$. $\square$
(`check.py` A: exact rational check, $54795$ coprime pairs $a, b \le 300$, $0$ failures.)

The first term is tiny: $0 < a/(bn) \le 1/b^2 \le 2/T^2$ in the octant.

## 4. The Weyl sums (proved, with Weil's bound as the cited input)

For $h \ge 1$ let $W_h = \sum_{(a,b) \in A} e(h\nu/n)$. By Lemma R and $|e(x) - 1| \le 2\pi|x|$,
$$W_h = \sum_{T/\sqrt2 \le b < T'} \ \sum_{a \in I_b,\ \gcd(a,b)=1} e\!\left(-\frac{h\,\bar a}{b}\right) \;+\; O\!\left(\frac{h\,|A|}{T^2}\right).$$
Inner sum: an incomplete Kloosterman-type sum over an interval. Completing (write $\mathbf 1_{I_b}(a) = \frac1b\sum_{c \bmod b}
\hat{\mathbf 1}(c) e(ca/b)$ with $\sum_c |\hat{\mathbf 1}(c)| \ll b\log b$) gives
$$\sum_{a \in I_b,\ (a,b)=1} e(-h\bar a/b) = \frac1b\sum_{c \bmod b} \hat{\mathbf 1}_{I_b}(c)\, S(-h, c; b), \qquad
|S(-h, c; b)| \le \tau(b)\,\gcd(h, c, b)^{1/2}\, b^{1/2}$$
(Weil's bound for Kloosterman sums, in Estermann's form for composite moduli; this is the only external input). Hence the inner sum is
$\ll h^{1/2}\,\tau(b)\, b^{1/2}\log b$, uniformly in the interval $I_b$ (any length, any position). Summing over $b < T'$:
$$W_h \ll h^{1/2}\, T'^{3/2} (\log T')^2 + h\,|A|\,T^{-2}.$$
With $T' \le 2T$ and $|A| \asymp T^2 |\Sigma| \delta$ (where $\delta = T'/T - 1$):
$$\frac{|W_h|}{|A|} \ll \frac{h^{1/2}\, (\log T)^2}{T^{1/2}\, |\Sigma|\,\delta} + \frac{h}{T^2}.$$

**Theorem S (sector Hooley).** For every fixed arc $\Sigma$ and fixed $\delta > 0$ the shifts $s_v$ over primitive $v$ in the annular
sector are equidistributed, with discrepancy (Erdos-Turan with $M = T^{1/3}$ terms)
$$D(A) \ll \frac{(\log T)^2}{T^{1/3}\, |\Sigma|\,\delta} ,$$
uniformly for $|\Sigma|\,\delta \ge T^{-1/3+\varepsilon}$ (and non-trivially down to $T^{-1/2+\varepsilon}$). $\square$

Remarks. (i) For $\Sigma = S^1$ this is Hooley's theorem (1963/64) restricted to $n \in [T^2, T'^2]$; the proof above is the standard one
via Lemma R (the reciprocity $\nu/n \equiv -\bar a/b + a/(bn)$ is the device used for roots of quadratic congruences, cf. Hooley 1963 and the
exposition in Iwaniec-Kowalski, ch. 21; recalled, medium confidence on the exact locations). (ii) The sector condition enters only through the
intervals $I_b$, and Weil's bound for incomplete sums is uniform in the interval: the sector costs nothing beyond the factor $1/|\Sigma|$ in
the relative error. No Hecke characters are needed; the "Hecke twist" view of PROOF.md was the right expectation but the reciprocity route is
simpler. (iii) We have not located the sector statement itself in print (no web in this fork); it is an immediate corollary of Hooley's
method, so it is labelled proved here but not claimed as new in substance.

## 5. Numerical check (`check.py` B, C)

Shifts computed directly from the definition ($\nu = a\,b^{-1} \bmod n$ with Python's modular inverse), not via Lemma R.

| sector (angle of $(a,b)$) | $t$ range | $M$ | discrepancy $D$ | $1/\sqrt M$ | $\max_{h\le 8}\lvert W_h\rvert/M$ |
|---|---|---|---|---|---|
| $[0.20, 0.50)$, width $0.3$ | $[2000, 4000)$ | $1094275$ | $0.00060$ | $0.00096$ | $0.0006$ |
| $[0.60, 0.63)$, width $0.03$ | $[2000, 4000)$ | $109410$ | $0.00215$ | $0.00302$ | $0.0015$ |
| quadrant (control) | $[2000, 4000)$ | $5729456$ | $0.00025$ | $0.00042$ | $0.0002$ |

Ten-bin histograms are flat to $\pm 0.3\%$. The observed $|W_h|$ are $10^{-5}$ to $10^{-7}$ of the proved bound $h^{1/2}T^{3/2}(\log T)^2$
(the bound is far from sharp; square-root cancellation $\sqrt{M}$ is what the data show). Thin annuli $t \in [T, 1.1T]$, sector width $0.3$,
$T = 500 \ldots 8000$: $D\sqrt M = 0.6$-$1.1$ throughout, i.e. the discrepancy is at the random-sample level and decays like $M^{-1/2}$,
better than the proved $T^{-1/3}$.

## 6. Consequence for the average vertex theorem

The proof of the Theorem in PROOF.md uses Lemma 5 once: to replace the average of $P^{(s_v)}(\lambda)$ over the primitive $v$ of a fixed
annular sector (arc $\Sigma_i$, $\lambda$-cell) by $\int_0^1 P^{(s)}(\lambda)\,ds$. $P^{(s)}(\lambda)$ is bounded and continuous in $s$ off a
finite set (PROOF.md), so equidistribution (Theorem S) suffices; no joint equidistribution with $\lambda_v$ or with the phases of Lemma 3 is
required, because the $\lambda$-dependence has already been frozen on the cell (error $O(\eta)$) and Lemma 3 is applied per direction before
the sum over $v$. The error term of Theorem S, $\ll (\log T)^2 T^{-1/3}/(|\Sigma_i|\delta)$ with $T \asymp R^{1/3}$, is $o(1)$ for fixed
cells and is absorbed into the $o(1)$ of the proof.

**Theorem (real-radius average, now unconditional).** For $K$ compact, strictly convex, $\partial K \in C^3$ with $\kappa > 0$, and
$H \to \infty$, $H = o(R^{1/3})$:
$$\lim_{R\to\infty}\frac1H\int_R^{R+H} r^{-2/3} f_0(r)\,dr = \frac{2I}{\pi^2}\,\Omega(K), \qquad \Omega(K) = \int_{\partial K}\kappa^{1/3}ds,
\quad \frac{2I}{\pi^2} = 0.54967 .$$
Status table update: "Lemma 5 in a sector (Hypothesis S)" moves from "not proved here" to "proved (Lemma R + Weil/Estermann bound)";
"Theorem for general $C^3$ strictly convex $K$" moves from "conditional on Hypothesis S" to "proved modulo the routine assembly of PROOF.md"
(the same status as the disc). Still open, unchanged: integer radii (Balog-Deshouillers' setting), the pointwise statement, the closed form of $I$.
