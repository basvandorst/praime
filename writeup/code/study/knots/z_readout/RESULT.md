# Z readout: what the sum rule of Theorem 7Z fixes about the near field

Fork hand-off, 24 Dec 2026. Scratch only. Files: `readout.py` (exact per-pair sum rule on a cell, split into bands, three weights), `cell9cc.log`, `spectrum.py` / `spectrum.log` (free directions of the near field), `PREDICTION.txt` (registered), `fresh.log` (test cell), `pred_numbers.txt`.

## 1. The class of exact-zero weights (proved)

For $N = pp'$, $p, p' \equiv 1 \pmod 4$ distinct, $\chi = (\cdot/N)$ even primitive, root number $1$. For a weight $W$ with Mellin transform $\widetilde W(s) = \zeta(2s)\,\Gamma_{\mathbb R}(s)\,g(s)$,

$$\sum_{k\ \mathrm{sqfree}}\chi(k)\,W\!\left(\frac{k}{\sqrt N}\right) = \frac{1}{2\pi i}\int \Lambda(s,\chi)\,g(s)\,ds + \sum_{h \mid N^\infty,\ h > 1}(\dots),$$

and the $h = 1$ term vanishes **for every $g$ odd about $s = 1/2$** ($g(1-s) = -g(s)$), since $\Lambda(s,\chi) = \Lambda(1-s,\chi)$. The $h > 1$ terms are $O(e^{-\pi p^2/\sqrt N})$, zero for our cells. Theorem 7Z is $g(s) = s - 1/2$. The class is infinite-dimensional: $g(s) = (s-\tfrac12)^{2j+1}$, or $g(s) = (s - \tfrac12)\cosh((s-\tfrac12)\ln\lambda)$, which gives the dilation family

$$W_\lambda(x) = \lambda^{-1/2}\,w(x/\lambda) + \lambda^{1/2}\,w(\lambda x), \qquad w(x) = \sum_{m \ge 1}v(m^2x),\quad v(x) = 2e^{-\pi x^2}(2\pi x^2 - \tfrac12).$$

(A single dilate $w(x/\lambda)$ is **not** exact: $\lambda^{s-1/2}$ is not even about $1/2$. $W_\lambda = W_{1/\lambda}$.) Odd $k$ only: multiply $\widetilde W$ by $(1 + \chi(2)2^{-s})$, i.e. $W(x) + \chi(2)W(2x)$; the weight then depends on $(2/p)(2/p')$, so the odd-$k$ identities hold class by class in $p \bmod 8$. All checks below use all squarefree $k$.

Equivalent statement (all $k$, no Möbius dressing): the pair profile $\Pi(r) = \mathbb E_{\rm pairs}[\chi_{pp'}(k)]$ at $k = r\sqrt{pp'}$ is a $+1$ eigenfunction of the cosine transform $\mathcal C$ at the self-dual scale, $\Pi = \mathcal C\Pi$ (Poisson summation for $\chi$ with $\tau(\chi) = \sqrt N$). This is the whole content: **the functional equation acts on $\mathbb Z$ as an integral transform of the scale variable, while over $\mathbb F_q[t]$ it acts as the permutation $d \mapsto 2n - 2 - d$ of degrees.** That difference decides the readout question (section 3).

## 2. The exact readout at the 9cc cell (computed)

`readout.py`: cell primes $\equiv 1 \pmod 4$ in $[8464, 14813)$ ($P = 334$, $111222$ ordered pairs), every pair at its own scale $\sqrt{pp'}$ (Gram matrices on a 33-point $\ln y$ grid, linear interpolation; the per-pair identity closes to rms $10^{-2}$, mean $10^{-4}$, the interpolation error). Units: mean per ordered pair of $\sum_{k \in \text{band}}\chi(k)W_\lambda(k/\sqrt{pp'})$ $=\int_{\rm band}U(r)W_\lambda(r)\,dr$ with $U$ the kernel-unit profile. Bootstrap over primes, 200 resamples.

| $\lambda$ | $k = 1$ (exact) | orthogonality band $1 < k < 0.3\sqrt{pp'}$ | near band $0.3 \le r < 7$ | far $r \ge 7$ | total |
|---|---|---|---|---|---|
| 1 | $+1.0000$ | $-1.087 \pm 0.266$ | $+0.086 \pm 0.266$ | $0$ | $-1.4\cdot10^{-4}$ |
| 2 | $+1.0607$ | $-1.409 \pm 0.358$ | $+0.349 \pm 0.358$ | $0$ | $+1.1\cdot10^{-4}$ |
| 3 | $+1.1547$ | $-1.630 \pm 0.441$ | $+0.475 \pm 0.441$ | $0$ | $+0.7\cdot10^{-4}$ |

The $\mathbb Z$ readout formula, exact per pair:
$$\int_{0.3}^{7}U(r)\,W_\lambda(r)\,dr = -\,W_\lambda(1/\sqrt N) - \int_{1/\sqrt N}^{0.3}U(r)\,W_\lambda(r)\,dr,$$
"the self-dual near field is fixed by the trivial term and the orthogonality-side deficit", the same shape as the $\mathbb F_q[t]$ readout $f = -1/(q-1) + q^2/((q-1)(I-1)) - \sum_d q^d\varepsilon_d/(I-1)$. Numbers: the trivial term $+1$ (here $w(0^+) = 1$, the $g = 1$ term of Theorem 2$'$) is cancelled by the orthogonality side to $0.09 \pm 0.27$ at $\lambda = 1$; the near band is consistent with zero against $w$. Note $w$ is supported on $r \lesssim 1.3$ ($w(1.5) = 0.02$): **the 7Z weight does not see the dip at $r \in [1.2, 2]$ or the excess at $[4.2, 7]$**; $W_\lambda$ reaches $r \approx 1.3\lambda$ with weight $\lambda^{-1/2}$, and at $\lambda = 2, 3$ the near band is $+0.35 \pm 0.36$, $+0.47 \pm 0.44$: no power at this cell size (334 primes).

## 3. Is the near field determined by the outside? No: 44 free directions (computed)

With $\Pi = \mathcal C\Pi$ and $\Pi$ known outside the band $B$, $(I - P_B\mathcal CP_B)\Pi_B = P_B\mathcal C\,\Pi_{\rm out}$. The near band is determined iff $P_B\mathcal CP_B$ has no eigenvalue $1$; eigenvalues near $1$ are directions the outside does not fix. `spectrum.log` (kernel $2\cos(2\pi x\xi)$ on $B^2$, 3000 points):

| band $B$ (in $r$) | eigenvalues $> 0.99$ | $> 0.9$ | $> 0.5$ | $2(b-a)^2$ |
|---|---|---|---|---|
| $[0.3, 7]$ (near field) | 43 | 44 | 46 | 90 |
| $[0.3, 3]$ | 6 | 7 | 8 | 15 |
| $[1.2, 2]$ (dip) | 0 | 0 | 1 (largest $0.69$) | 1.3 |
| $[0.9, 2]$ | 0 | 1 | 2 | 2.4 |
| $[4.2, 7]$ (excess) | 6 | 7 | 9 | 16 |

So the self-duality fixes the near field only up to a $\approx 44$-dimensional space (the self-dual half of the Landau–Pollak count $2(b-a)^2$). The dip band alone is fixed by *everything else* (largest eigenvalue $0.69$), but "everything else" includes the rest of the near field. **Over $\mathbb F_q[t]$ the count is zero**: the degree permutation $d \mapsto 2n-2-d$ plus the single sum rule determine $\Pi(n, n)$ from $d \le n - 2$ (Theorem 2). That is why the $\mathbb F_q[t]$ readout is a formula and the $\mathbb Z$ readout is a family of integral constraints with 44 missing numbers on the near band. A $\mathbb Z$ derivation of $f$ must supply those from the prime side (the near-field column variance $V_A(r)$, 9jj), not from the functional equation.

## 4. Registered test (see `PREDICTION.txt`, `fresh.log`)

Hypothesis H: the orthogonality-side profile is universal in $r$, so the orthogonality band scales as $y/(P-1)$ between cells; then the exact identity predicts the near-band integral at a fresh cell from the training numbers. Fresh cell: primes $\equiv 1 \pmod 4$ in $[12000, 16000)$.

Registered 16:33:51 UTC (`PREDICTION.txt`), measured afterwards (`fresh.log`, $P = 213$, $45156$ pairs; identity closes to rms $3\cdot10^{-3}$):

| $\lambda$ | predicted near band (H) | measured near band | combined s.e. | pull | measured orthogonality band |
|---|---|---|---|---|---|
| 1 | $+1.11 \pm 0.52$ | $-0.01 \pm 0.43$ | $0.67$ | $1.7$ | $-0.99 \pm 0.43$ (predicted $-2.11$) |
| 2 | $+1.68 \pm 0.70$ | $+0.58 \pm 0.58$ | $0.90$ | $1.2$ | $-1.64 \pm 0.58$ (predicted $-2.74$) |
| 3 | $+2.01 \pm 0.86$ | $+0.37 \pm 0.75$ | $1.14$ | $1.4$ | $-1.53 \pm 0.75$ (predicted $-3.17$) |

Clauses: (A) pass at $1.7$ s.e., (B) pass at $1.2$ and $1.4$ s.e., (C) **fail** (the $\lambda = 1$ near band is $-0.01$, not positive), (D) refutation not triggered ($1.7 < 2$ s.e. from the prediction). **Verdict: no power.** The measured values sit at the alternative "near band $pprox 0$ at every cell, orthogonality band $pprox -1$ exactly cancelling the trivial term" ($-0.99$ here, $-1.09$ at the training cell at $\lambda = 1$), which does not scale as $y/(P-1)$ as H demands; the two scenarios differ by $1.1$ against a combined error of $0.67$. To separate them: cells with $P \gtrsim 1500$ primes (error $\propto P^{-1/2}$ at fixed $y/P$; a $[0.4, 0.7)M$ cell at $M pprox 10^5$ needs the Gram pass over $k \le 8\cdot 10^5$: about 10 minutes with the present code). *(registered: two weak passes, one fail, no refutation; no power)*

## 5. Summary and labels

- Class of exact-zero weights: all $\widetilde W = \zeta(2s)\Gamma_{\mathbb R}(s)g(s)$ with $g$ odd about $1/2$; dilation family $W_\lambda$; single dilates are not exact; odd-$k$ variant class by class in $p mod 8$. *(proved)*
- $\mathbb Z$ readout formula: near-band integral of $U$ against each $W_\lambda$ $= -W_\lambda(1/\sqrt N) - $ orthogonality-band integral, exact per pair; verified to $10^{-2}$ per pair on two cells. *(proved; computed)*
- The readout fixes the near field only up to $pprox 44$ free directions on $[0.3, 7]$ (self-dual half of $2(b-a)^2$), because the $\mathbb Z$ functional equation is an integral transform in the scale, not a permutation of degrees as over $\mathbb F_q[t]$ (where the count is $0$ and Theorem 2 is a formula). The 7Z weight $w$ itself is blind to the dip ($r \in [1.2, 2]$) and the excess ($[4.2, 7]$). *(computed; the structural statement is proved by the spectrum bound)*
- Numbers: at both cells the trivial term $+1$ is cancelled by the orthogonality side to within errors ($-1.09 \pm 0.27$, $-0.99 \pm 0.43$), near band $pprox 0$ against $w$; against $W_2, W_3$ the near band is $+0.35$ to $+0.58$ with errors of the same size. *(computed)*
- Consequence for the programme: $f$ (the $\Phi_4$-window value) is not derivable from the functional equation plus the orthogonality side; the missing input is the near-field column variance $V_A(r)$ on $[0.3, 7]$ from the prime side, as 9jj says. The useful exact statement is the family of constraints, which any derived $V_A$ must satisfy (a check, not a derivation).

