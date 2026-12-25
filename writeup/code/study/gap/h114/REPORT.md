# gapH114: referee of Theorem W (h108) and Theorem L (h110)

Loops 765–768. Files: `REPORT.md` (this), `refW.py`, `refW.json`, `refL.py`, `refL.json`. Own code throughout; no file of h108/h110 was reused.

## Verdicts

| theorem | verdict |
|---|---|
| Theorem W (a) upper bound, Lemma 1′, Lemma 2′, first inequality of (b), order statements of (c) | **holds** |
| Theorem W (b), displayed second inequality | **fails as written** for $z < Y^{1/3}$ (counterexample below); holds after fix (ranges and constants) |
| Theorem L: Lemma C1, Lemma C2, the slack-$\sigma$ covering, Proposition S | **holds after fix**: the floor $y = 1$ must be treated as a cut (columns with $\lfloor Y/x\rfloor \le r_x$), cost $\le 3$ in the bound; the mod-2 case needs one sentence |
| Lemma C3 ($D_{\max} = \lfloor(r-1)/2\rfloor$, $\mathbb Z$-span $= \mathbb Q$-span) | **holds** (computed): 16 sets, including $\{4, 6\}$ and $\{2, 9\}$, and no exception among all sets of $\le 3$ periods $\le 12$ |

## A. Theorem W

**Lemma 1′ (holds).** For $(x, y)$ in the shell with $x > h$: $x(y+1) = xy + x > Y + x > Y + h$ and $x(y-1) = xy - x \le Y + h - x < Y$. Both neighbours are outside the shell. The representation is $1$ at $(x, y)$ and $0$ at $(x, y+1)$, so some piece contains exactly one of the two (mod 2: an odd number of pieces), an edge meets the segment, and for a non-vertical edge $0 < \ell(x) - Y/x \le 1 + h/x < 2$. Columns $x \le h$ (where two shell points per column are possible) are excluded from $C$ and from the lower bound; the upper bound counts them separately ($\sum_{x \le h}(h/x + 1)$, the $+1$'s inside $A - z$): consistent. Checked: at $Y = 10^6, 10^8, 10^{10}$ with $z = Y^{1/3}$ no column holds two shell points and no shell point has a shell neighbour ($39, 45, 68$ points, matching h108).

**Lemma 2′ (holds).** For $\varphi = Y/t - \ell(t)$ convex, $\{|\varphi| \le 2\} = \{\varphi \le 2\} \setminus \{\varphi < -2\}$ is at most two intervals, and on each $\varphi(a), \varphi(b) \le 2$, $\varphi(m) \ge -2$ give $c(b-a)^2/4 \le 8$ with $c \ge Y/(4a^3)$ for $b \le 2a$: $(b - a)^2 \le 128a^3/Y$. The case $b > 2a$ is excluded by applying the same bound to $[a, 2a]$: $a \ge Y/128$, impossible below $\sqrt Y$ for $Y > 2^{14}$. Adversarial test (`refW.py`, $Y = 10^8$, 1500 lines: shifted tangents, chords through staircase points, integer slopes, all with slack up to $2$): never more than $2$ components, longest component $0.361$ of the bound, weight per line $\le 0.353$ against the allowed $2$.

**(b), first inequality (holds).** Each interval of an edge's support has $\le L(a) + 1 \le L(x) + 1$ integers, each of weight $\le 1/(L(x) + 1)$, so $\le 1$ per interval, $\le 2$ per edge, $\le 1$ per vertical edge: $E \ge \frac12\sum_{x \in C}\min(1, 1/(L(x) + 1))$. Values: $0.516, 0.502, 0.611$ at the three test points (h108's script used the weaker weight $w/25$ and reports $0.49, 0.48, 0.58$); the paper's $h/37$ at $z = Y^{1/3}$: $0.38, 0.54, 0.62$. Consistent.

**(b), displayed second inequality (fails as written).** The text claims $E \ge \frac12\#\{x \in C : x \le Y^{1/3}/5\} + \frac{\sqrt Y}{2(8\sqrt2 + 1)}\sum_{x \in C,\ x > Y^{1/3}/5}x^{-3/2}$ and justifies it by "$1/(L+1) \ge 1/((8\sqrt2 + 1)L)$ because $L \ge 1$". Two errors. (i) For $x \le Y^{1/3}/5$ the weight is $\min(1, 1/(L+1)) \le 1/2$, not $\ge 1$, so the first term can be at most $\frac14\#$, not $\frac12\#$. (ii) The second term's coefficient $\sqrt Y/(2(8\sqrt2+1))$ equals $\frac12\cdot\frac{8\sqrt2}{(8\sqrt2+1)L}$, and $\frac1{L+1} \ge \frac{8\sqrt2}{(8\sqrt2+1)L}$ holds iff $L \ge 8\sqrt2$, i.e. $x \ge Y^{1/3}$, not on $(Y^{1/3}/5, Y^{1/3}]$ where $L$ runs from $1.01$ to $11.3$. Counterexample (`refW.py`, exact shells): $Y = 10^8$, $h = 20$, $z = 50$: first inequality $7.457$, displayed right side $10.955$; $z = 100$: $3.839$ against $5.132$; $Y = 10^6$, $h = 14$, $z = 10$: $3.753$ against $5.332$. At $z = Y^{1/3}$ the ranges are empty or in the valid regime and the display is numerically true ($0.498 \le 0.516$ etc.), which is why h108's checks did not catch it.

*Fix.* Replace the display by
$$E \ \ge\ \frac1{4.04}\,\#\{x \in C : x \le Y^{1/3}/5\} \;+\; \frac1{2(8\sqrt2+1)}\,\#\{x \in C : Y^{1/3}/5 < x \le Y^{1/3}\} \;+\; \frac{\sqrt Y}{2(8\sqrt2+1)}\sum_{x \in C,\ x > Y^{1/3}}x^{-3/2},$$
each term from the first inequality ($L \le 1.02$, $L \le 8\sqrt2$, $L \ge 8\sqrt2$ respectively). Consequently in (c) the average lower bound reads $\frac h4\ln\bigl(Y^{1/3}/(5\max(z,h))\bigr) + \Theta(h)$ (not $h\ln(\cdot)$), still $\asymp h\ln Y$. The qualitative theorem, $\Theta(h\ln Y)$ pieces in the model and $\Theta(h)$ at the locator's band, is unaffected.

**(a) (holds).** Point pieces: one edge each, disjoint, exact. $\#S \le (A - z) + \sum_{x \le h}h/x \le (A - z) + h\ln h + h$ (the $+1$ per column $x \le h$ is inside $A - z$).

**(c) (holds with the constant fix).** The average statements are exact expectations over $n$ uniform in a block; the shell-column probability $h/x$ for $x > h$ is exact for $Y$ uniform mod $x$.

One remark outside the theorem's wording: the half-count difference $D_{\rm half}(Y+h) - D_{\rm half}(Y)$ also contains the columns $a \in (\sqrt Y, \sqrt{Y+h}]$ (at most one for $h \ll \sqrt Y$) with $\lfloor(Y+h)/a\rfloor \approx \sqrt Y$ points each; one vertical segment piece per such column (cost $1$). The shell over a fixed band, as h108 defines it, omits this; it changes nothing in the orders.

## B. Theorem L

**Lemma C1 (holds).** Combs of period $p$ span all $p$-periodic sequences $= \ker(T^p - 1)$, dimension $p$. For several periods, $\sum_p\ker(T^p - 1) = \ker\,\mathrm{lcm}_p(T^p - 1) = \ker\prod_{d \in \mathcal D(P)}\Phi_d$ (over $\mathbb Q$: $\ker f + \ker g = \ker\,\mathrm{lcm}(f, g)$ since $\dim = \deg f + \deg g - \deg\gcd$), dimension $r = \sum_{d \in \mathcal D(P)}\varphi(d)$. Correct. (The text's parenthetical "equality iff pairwise coprime... (no: ...)" is a visible correction left in the manuscript; delete it: $r_x \le \sum_{p}p$ always, with equality iff $|P_x| = 1$.)

**Lemma C2 (holds; two fixes of scope).** With $\Phi = (T-1)\Psi$, $\phi_j = \psi_j - \psi_{j-1}$ ($\psi_{-1} = \psi_r = 0$) and $\sum_{j \ge m}\phi_j = -\psi_{m-1}$; the recurrence at $y_0 = Y_x + r$ (window $[Y_x, Y_x + r] \subseteq [Y_x - D, Y_x + D]$ when $D \ge r$) gives $\psi_{r-1} = \pm\Psi(0) \ne 0$ because $\Phi(0) = \pm1$. So $D \le r - 1$. Two points the text does not handle:
1. *The floor $y = 1$.* The identity on a column is $f(y) = \mathbf 1[1 \le y \le Y_x]$, not $\mathbf 1[y \le Y_x]$. If no cut height lies below the staircase before $y = 1$, the lemma's window may contain $y \le 0$ where $s = 0$. Fix: treat $y = 1$ as a cut; then Lemma C2 yields a genuine edge within $r_x + 1$ of $Y_x$ unless $Y_x - 1 \le r_x - 1$, i.e. $Y_x \le r_x$, which happens only in columns $x > Y/(r_x + 1)$. Their total weight is $\sum_{x > Y/(\sigma)}\sqrt{Y/\sigma}\,x^{-3/2} \le 2\sqrt{\sigma/\sigma} + 1 \le 3$, so Theorem L's bound loses at most $3/18$: $E \ge \frac1{18}\sum_xw(x) - 1$. Harmless, but the statement should carry it.
2. *Mod 2.* The proof is over $\mathbb Q$. Mod 2 the comb span is $\ker\,\mathrm{lcm}_p(T^p - 1)$ over $\mathbb F_2$, of degree $\tilde r \le r$ with constant term $1$; the same telescoping with $\tilde\Phi = (T-1)\tilde\Psi$ gives $D \le \tilde r - 1 \le r - 1$. One sentence to add.

*No circularity in $r_x$.* The stretch $(c_{\rm lo}, c_{\rm hi})$ is the gap between the nearest cut heights around the staircase, defined from the configuration alone; the active pieces are those contributing on the gap; $P_x$ and $r_x$ follow. Well defined. The edge producing the nearest cut height may belong to a piece of any period; only its line matters, and $|\ell(x) - Y/x| \le r_x + 2 \le \sigma$.

**Lemma C3 (holds, computed).** Own brute force (`refL.py`: $\mathbb Q$ by rank, $\mathbb Z$ by a column Hermite normal form, windows up to length $25$): for the 16 sets $\{2\}, \{3\}, \{4\}, \{2,3\}, \{4,6\}, \{2,9\}, \{3,4\}, \{2,3,5\}, \{6,9\}, \{4,9\}, \{5,8\}, \{8,9\}, \{6,8\}, \{2,5,7\}, \{3,5,7\}, \{7,9\}$: $D_{\max}^{\mathbb Q} = D_{\max}^{\mathbb Z} = \lfloor(r-1)/2\rfloor$ = the recurrence prediction, e.g. $\{4,6\}$: $r = 8$, $D = 3$; $\{2, 9\}$: $r = 10$, $D = 4$; $\{8, 9\}$: lcm $72$, $r = 16$, $D = 7$. Reason, made explicit: a window of $2D + 1 \le r$ points is always matchable (initial values are free), and for $2D + 1 > r$ the obstruction is a vanishing middle coefficient of the palindromic $\Psi$; among all sets of at most three periods $\le 12$ none has a vanishing middle coefficient, so $D_{\max} = \lfloor(r-1)/2\rfloor$ throughout that range (the middle coefficients found are $1$–$15$, all positive). Adversary with coefficients in $[-3, 3]$: $\{2, 3\}$ at $D = 2$, all $7^5$ vectors, none matches; $\{4, 6\}$ at $D = 4$, infeasible over $\mathbb Z$ by the exact solve.

**Theorem L assembly (holds).** Slack $\sigma$: $(b-a)^2 \le 16\sigma/c \le 64\sigma a^3/Y$, two intervals of length $8\sqrt\sigma a^{3/2}/\sqrt Y$. Weight $w = \min(1, \sqrt{Y/\sigma}\,x^{-3/2})$: an interval carries $\le (L_\sigma + 1)\min(1, 8/L_\sigma) \le 9$, an edge $\le 18$, a vertical edge $\le 1$. $\sum_xw \approx 2Y^{1/3}/\sqrt\sigma$ at $z = Y^{1/3}$. With the floor fix: $E \ge Y^{1/3}/(9\sqrt\sigma)\,(1 + o(1)) - 1$.

**Proposition S (holds).** Every point of $R_Y$ lies in some piece (also mod 2: an odd number $\ge 1$); a piece of period $\ge \Pi$ holds $\le \#R_Y/\Pi + A$ points; $n(\#R_Y/\Pi + A) \ge \#R_Y$ gives $n \ge \frac12\min(\Pi, \#R_Y/A)$.

## Labels

| item | label |
|---|---|
| W: Lemmas 1′, 2′, (a), first inequality of (b), orders in (c) | holds |
| W: displayed second inequality of (b), constants in (c) | fails as written for $z < Y^{1/3}$ (exact counterexamples $7.46$ vs $10.96$, $3.84$ vs $5.13$, $3.75$ vs $5.33$); holds after the three-range fix |
| L: Lemmas C1, C2, Theorem L, Proposition S | holds after fix (floor $y = 1$ as a cut, loss $\le 1$; mod-2 sentence; delete the stray parenthetical in section 2) |
| L: Lemma C3 | holds (computed, 16 sets; no exception for $\le 3$ periods $\le 12$) |
| score | no change recommended: both are model theorems, now refereed |
