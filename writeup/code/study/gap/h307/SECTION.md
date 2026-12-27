
## 352. How much of the project depends on the powers-of-ten grid? **A null on four of five sections, one genuine correction, and the grid's fault is not powers of ten but *even* powers of ten** (h307, registered before any run; [`../gap/h307/PREDICTION.txt`](../gap/h307/PREDICTION.txt), `grid.py` and five run scripts, five json)

Section 349 found that the standing warning *"the first piece of the band is the extreme of every statistic"* is conditional on $c = Y-x_0^2$ being $o(x_0)$, and that every scale $10^{2k}$ is a perfect square with $c=0$ exactly. This audits the exposure.

**1. Two structural identities settle most of it.** $(x_0+1)^2 = x_0^2+2x_0+1 > Y$ gives $0 \le c \le 2x_0$ for every $Y$ ($0$ violations over $200\,000$ random $Y$, max $c/x_0 = 1.99998$), hence at the first piece
$$\beta - 1 \;=\; \frac{c}{x_0^2} \;\le\; \frac{2}{x_0}, \qquad \frac1{\lVert\beta\rVert} \;=\; \frac{x_0^2}{c} \;\ge\; \frac{x_0}{2} \;\gg\; \ell .$$
So **the band top always sits within $2/x_0$ of an integer rotation step, for every $Y$**, and the rotation cannot close on a piece. Measured $V/n^2$ at $n=\ell$: exactly $1.000000$ at $c=0$, and $0.990622$–$0.996747$ with median $0.994836$ over $13$ random $Y$ with $c/x_0\in[0.3,1.7]$; held out, $0.99568$ at $10^{13}$ and $0.99840$ at a random $Y$ near $10^{13}$. **Sections 344 and 346 need no side condition** — their band-top findings are universal, and the perfect square is the boundary case of a law, not an artefact of it. (P1, P2 upheld; P2's band was registered one-sided because $V \le n^2$ identically.)

**2. The forced-interval effect is a knife-edge, and section 334's $c=o(x_0)$ is its $k=0$ case.** Since $Y = (x_0+t)(x_0-t) + (t^2+c)$, the residue is $r_t = (t^2+c)\bmod(x_0+t)$, so $t\in S_-$ needs $t^2+c \equiv \text{small} \pmod{x_0}$ — which has solutions near $t_0=\sqrt{kx_0-c}$ for **any** integer $k$, not only $k=0$. The exposed family is therefore
$$g \;:=\; \mathrm{dist}(c,\;x_0\mathbb Z) \;<\; x_0/M .$$
First-piece over interior ratio of $\lvert S_-\rvert/\ell$, same $Y$ on both sides:

| | ratio |
|---|---|
| $g < x_0/M$ ($n=5$, includes every even power of ten at $g=0$) | $2.28,\ 3.13,\ 3.32,\ 3.32,\ 3.25$ — median $\mathbf{3.25}$ |
| $g \ge x_0/M$ ($n=9$) | $0.68$–$1.44$ — median $\mathbf{0.93}$ |

Outside the family there is **no excess at all**. The initial-segment count is exact: $T = \lfloor\sqrt{x_0/M-c}\,\rfloor$ when $c<x_0/M$ and $0$ otherwise, $0$ violations of $13$, and $0$ of $8$ random $Y$ with $c/x_0\in[0.3,1.7]$ has $T\ne0$ (P3).

**3. The grid's fault is *even* powers of ten.** Held out, $Y=10^{13}$ has $c/x_0 = 1.3203$ and $g/(x_0/M) = 23.1$ — far outside the family — and its ratio is $\mathbf{0.805}$, no excess (H1). So "powers of ten" was the wrong diagnosis; $10^{2k}$ is a perfect square and $10^{2k+1}$ is not, and only the former is exposed. Section 346's giant partial quotient $a_1 = 2\,395\,053$ is at $Y=10^{13}$, outside the family, so it is a fact about the band top and not about the grid.

**4. Two controls in the log are not controls.** Section 334's non-square controls $Y=10^{12}+1$ ($c/x_0 = 10^{-6}$) and $Y=999\,999\,999\,989$ ($c/x_0 = 1.99999$ but $g = 10$ against threshold $19\,230$) **both sit inside the family**, which is why both reproduced the same $\rho$; and section 335's two "$c\ne0$ scales" $10^{16}+12345$ and $10^{16}+1$ have $c/x_0 = 1.2\cdot10^{-4}$ and $10^{-8}$. Section 334's conclusion stands on its item 2 derivation and its item 3 $c/x_0$ sweep, not on the controls. Both named in advance (P4a).

**5. Section 337's owed item, answered against my own prediction.** 337 fixed $Y=x_0^2+1$ throughout and owed $c\asymp x_0$. I predicted the super-cancellation was a property of the forced segment, so $Q$ would return to the ordinary range once no forced interval exists. It does not: median $Q_- = \mathbf{0.2535}$ over $11$ random $Y$ with $c/x_0\in[0.3,1.7]$ (range $0.0094$–$0.4596$), and $0.4745$, $0.2870$ held out. The effect is general in $c$. It is also **not a new effect** — section 344 dissolved it as a median statistic read against a mean-scaled null, and this extends that dissolution to all $c$.

**6. The grid to use.** Random $Y$ uniform in a dyadic range, **reporting $g/(x_0/M)$ beside every first-piece figure and flagging any draw below $1$**. Checked, so that this is a finding and not advice: $c/x_0$ is uniform on $[0,2)$ to max deviation $0.0208$ over $2000$ draws (registered $<0.05$), median $1.0251$; and a bulk statistic — interior $\lvert S_-\rvert/\ell$ normalised by $2/M$ — agrees between the two grids to $\mathbf{1.1\,\%}$ ($0.4991$ against $0.5047$), well inside the registered $10\,\%$, so random $Y$ carries no bias of its own (P6). The flag is needed because $\mathbf{13.5\,\%}$ of random $Y$ at $10^{12}$ land in the exposed family, against the derived $\approx2/M = 0.154$ — a random grid is not automatically safe, it is only *diagnosable*.

**Amendments applied** (four, dated banners, quoted with replacements): 334 item 6 (the sentence split into its two scopes, plus 4 above and the even/odd correction); 335 item 2 (its $c\ne0$ scales); 337's Owed (answered by 5); 346's citation of 334 (qualified, its own use noted as the sound one).

### Clauses

**P1, P2, P3, P6 upheld; P4 partly wrong; P5 failed.** P4: both non-controlling controls were named in advance, but I registered *"zero conclusions change"* and 5 changes one reading, so the audit is not the clean null I predicted. **P5 failed, and my band was the project's own sixth limits axis**: I derived $[0.45,1.10]$ from the half-normal median $0.674$ — a median registered against a mean-scaled null, the exact axis revision 4 added hours earlier on 337's and 342's account. Held out, **H1 and H2 hold, H3 fails narrowly** ($Q_-=0.4745$ at $10^{13}$ against my threshold $0.45$, with $n=58$).

**Disclosed.** My first $Q$ used $u = r/D$ and returned $10$–$21$, a factor $\approx45$ from 337's figures; 335's sums being $O(1)$ forces the rescaled $u = Mr/D$ on $[0,1)$. After the fix I get $0.6315, 0.1435, 0.3191$ at 337's own three scales against its $0.236, 0.355, 0.234$ — the same statistic in kind and magnitude but **not digit-identical**, so section 5's verdict rests on a reproduction in kind, not an exact rebuild of 337's pipeline. My $\lvert S_-\rvert/\ell$ is also an order of magnitude above 349's, so all comparisons here are first-piece against interior **at the same $Y$ with the same code**, never against another section's absolute figure. And D3 as registered covered only $k=0$: I found the wider $g$-law from a row of my own table — $Y=999\,999\,999\,989$ with $T=0$ yet the full excess — not by prediction.

Score **47**, unmoved: four sections are cleared, one owed item is answered, two controls are retired, and nothing here makes a bound.
