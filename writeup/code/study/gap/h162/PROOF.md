# gapH162: the exact threshold of Lemma Q, and what it does to the constant of Theorem Q

Files: `PROOF.md` (this), `wstar.py` + `wstar.log` + `wstar.json` (the criterion, its brute-force verification by exact rank over $\mathbb Q$ and $\mathbb F_2$, and the tables). Loops 1021–1024. Written 04:24–04:3x UTC, 26 Dec 2026. Inputs: h158 `THEOREM.md` (Lemma Q, Theorem Q), h160 `REPORT.md` (referee; the threshold data for $q \le 5$).

Question (section 195): is the true threshold $W^{\ast}(D)$ of Lemma Q linear in $q$ for periods $\le q$, so that the constant of Theorem Q drops from $\asymp q$ to $\asymp\sqrt q$?

**Answer: no.** The exact threshold is governed by the degree of $\mathrm{lcm}_{d \in D}(x^d - 1)$, which for $D = \{1, \dots, q\}$ is $\sum_{m \le q}\varphi(m) \approx 3q^2/\pi^2$: the threshold is quadratic in $q$, about $0.152\,q^2$, and the constant of Theorem Q improves only from $5.66q + 6.66$ to about $3.1q$ (exactly: $8\sqrt{\lfloor\Phi(q)/2\rfloor + 1} + 1$ over $\mathbb Q$ for $q \le 40$, and provably $8\sqrt{\Phi(q)} + 1 \le 4.6q + 4$ for both fields, $\Phi(q) = \sum_{m \le q}\varphi(m)$). The referee's "linear" reading came from $q \le 5$, where $\Phi(q)/2 \approx q$.

## 1. The exact criterion (proved)

Setting. $K = \mathbb Q$ or $\mathbb F_2$. $D = \{d_1 < \dots < d_k\}$. $S_N(D)$ = the $K$-span of the $d_j$-periodic sequences restricted to $[1, N]$. $s_W$ = the step: $1$ on $[1, W]$, $0$ on $[W + 1, 2W]$. $W^{\ast}(D)$ = the least $W$ with $s_W \notin S_{2W}(D)$. (Integer-valued representations are in particular $\mathbb Q$-representations, so $W^{\ast}_{\mathbb Z} \le W^{\ast}_{\mathbb Q}$: the $\mathbb Q$ threshold is a valid threshold for the exact model, the $\mathbb F_2$ threshold for the mod-2 model.)

Let $P = P_D = \mathrm{lcm}_{d \in D}(x^d - 1) \in K[x]$, $\deg P =: g$. Over $\mathbb Q$, $P = \prod_{m \in M(D)}\Phi_m$ with $M(D)$ the set of divisors of elements of $D$, so $g = \sum_{m \in M(D)}\varphi(m) \le \sum_jd_j$. Over $\mathbb F_2$ the lcm has repeated factors ($x^{2^ab} - 1 = (x^b - 1)^{2^a}$) but the same degree for $D = \{1, \dots, q\}$ (checked: `degP_F2` = `degP` for all $q \le 40$).

**Lemma A (span = recurrence kernel).** Let $E$ be the shift. For global sequences, $\ker(x^d - 1)(E)$ is the space of $d$-periodic sequences, of dimension $d$, and $\ker A(E) + \ker B(E) = \ker\mathrm{lcm}(A, B)(E)$ (the inclusion $\subseteq$ is clear; dimensions agree since $\dim(\ker A \cap \ker B) = \deg\gcd(A, B)$ and $\deg A + \deg B - \deg\gcd = \deg\mathrm{lcm}$). So the span of the $d_j$-periodic sequences is $\ker P(E)$, of dimension $g$. Restricted to $[1, N]$: for $N \ge g$ the restriction is injective (a solution of a recurrence of order $g$ is determined by $g$ consecutive values) and its image is exactly $\{u \in K^N : P(E)u(n) = 0 \text{ for } 1 \le n \le N - g\}$ (both have dimension $g$, and the image is contained in the right-hand side); for $N < g$ the restriction is onto $K^N$ (the kernel of the restriction has dimension $g - N$).

**Lemma B (the step).** $P(E)s_W(n) = \sum_{i=0}^{g}c_is_W(n + i) = \sum_{i=0}^{W - n}c_i$ for $n \le W$ and $0$ for $n > W$, where $P = \sum c_ix^i$. The partial sums $r_L := \sum_{i \le L}c_i$ are the coefficients of $R(x) := P(x)/(1 - x)$, a polynomial of degree $g - 1$ since $(x - 1) \mid P$: $R = -P/(x - 1)$ over $\mathbb Q$, $R = P/(x + 1)$ over $\mathbb F_2$.

**Theorem (criterion).** For $2W \ge g$: $s_W \in S_{2W}(D)$ iff $r_L = 0$ for every $L \in [g - W, W - 1]$. For $2W < g$: $s_W \in S_{2W}(D)$ always. Hence
$$W^{\ast}(D) = \min\{W : 2W \ge g,\ \exists L \in [g - W, W - 1]\ r_L \ne 0\} = \Bigl\lceil\tfrac{g + 1}2 + \delta(D)\Bigr\rceil,\qquad \delta(D) = \min_{r_L \ne 0}\Bigl|L - \tfrac{g - 1}2\Bigr|,$$
and representability is monotone (the window $[g - W, W - 1]$ grows with $W$), which proves the monotonicity the referee observed.

*Proof.* Lemma A reduces membership to $P(E)s_W(n) = 0$ for $1 \le n \le 2W - g$; by Lemma B this is $r_{W - n} = 0$ for those $n$, i.e. $r_L = 0$ for $L \in [W - (2W - g), W - 1] = [g - W, W - 1]$. $\square$

Since $R$ is palindromic (product of the cyclotomic factors other than $\Phi_1$, up to sign) the window is symmetric about $(g - 1)/2$, and $r_0 = R(0) = \pm1 \ne 0$ ($\Phi_m(0) = \pm1$; over $\mathbb F_2$, $R(0) = 1$). Two corollaries:

**Corollary 1 (Lemma Q$^{+}$, both fields).** $W^{\ast}(D) \le g = \deg\mathrm{lcm}_{d \in D}(x^d - 1) \le \sum_jd_j$. (Take $L = 0$: it lies in the window once $W \ge g$.) This replaces Lemma Q's $1 + \sum d_j$ by $\deg\mathrm{lcm}$, which is smaller as soon as the periods share factors.

**Corollary 2 (lower bound).** $W^{\ast}(D) \ge \lceil g/2\rceil$ always, and $W^{\ast}(D) = \lfloor g/2\rfloor + 1$ exactly when a middle coefficient of $R$ is non-zero ($\delta \le 1/2$).

## 2. Verification and tables (computed; `wstar.py`)

Criterion against brute force (exact rank of the periodic basis on $[1, 2W]$, all $W \le 1 + \sum d$), both fields, 17 period sets ($\{1\}$ to $\{2, \dots, 8\}$, including the referee's $\{5, 6, 7\}$): 34 of 34 agree, representability monotone in every case.

Full sets $D = \{1, \dots, q\}$, $q \le 40$: over $\mathbb Q$, $W^{\ast} = \lfloor g/2\rfloor + 1$ for every $q$ (the middle coefficient of $\prod_{2 \le m \le q}\Phi_m$ never vanished), with $g = \Phi(q) = \sum_{m \le q}\varphi(m)$: $g = 10, 32, 128, 278, 490$ at $q = 5, 10, 20, 30, 40$ and $W^{\ast} = 6, 17, 65, 140, 246$; at $q = 40$, $g/q^2 = 0.306$ against $3/\pi^2 = 0.304$ and $W^{\ast}/q^2 = 0.154$. Over $\mathbb F_2$ the middle coefficients sometimes vanish and $W^{\ast}$ exceeds $\lfloor g/2\rfloor + 1$ by $1$ to $6$ ($q = 3, 7, 11, 14, 15$ ($+6$), $16, \dots$; $q = 30$: $+5$, $q = 38$: $+5$); always $W^{\ast} \le g$ (Corollary 1). The referee's values $2, 3, 4, 6$ at $q = 2, \dots, 5$ are reproduced; they are $\lfloor\Phi(q)/2\rfloor + 1 = 2, 3, 4, 6$, i.e. the quadratic law read at small $q$.

Tails $\{q - r, \dots, q\}$ and 40 random sets in $[1, 30]$: over $\mathbb Q$, $W^{\ast} = \lfloor g/2\rfloor + 1$ in every case; over $\mathbb F_2$ offsets up to $+10$ (e.g. $\{6, 25\}$: $16$ against $26$), and $W^{\ast}_{\mathbb F_2} \le g$ always. Single period $\{q\}$: $g = q$, $W^{\ast} = \lfloor q/2\rfloor + 1$ (the step cannot be $q$-periodic over a window longer than $q$: the natural $\asymp\max d$ case). So "$W^{\ast} \asymp \max d$" holds for one period and fails as soon as the lcm is large: $W^{\ast}$ is governed by $\deg\mathrm{lcm}$, not by $\max d$ or by $\sum d$.

Asymptotics for the full set (recalled: $\Phi(q) = \frac3{\pi^2}q^2 + O(q\log q)$): $W^{\ast}_{\mathbb Q}(\{1..q\}) = \frac3{2\pi^2}q^2 + O(q\log q) = 0.152\,q^2 + O(q\log q)$, *provided* the middle coefficient of $\prod_{2 \le m \le q}\Phi_m$ is non-zero (verified $q \le 40$; not proved in general; in any case Corollary 1 gives $W^{\ast} \le \Phi(q)$ unconditionally, both fields).

## 3. Consequence for Theorem Q (derived)

Theorem Q's proof uses Lemma Q only through the window half-length $W$ in Lemma 1$_W$ (the identity on $\{x\} \times [Y/x - W, Y/x + W]$, which contains $W$ lattice points on each side of the staircase), and the constant is $8\sqrt W + 1$. Lemma 1$_W$ needs $W \ge W^{\ast}(T)$ for the set $T$ of vertical periods present. Three forms:

1. **Set-adapted (proved, both fields):** $E \ge (1 + o(1))Y^{1/3}/(8\sqrt{W^{\ast}(T)} + 1)$ with $W^{\ast}(T)$ given by the criterion (computable from $T$), and the uniform bound $W^{\ast}(T) \le \deg\mathrm{lcm}_{t \in T}(x^t - 1)$.
2. **Worst case over $T \subseteq [1, q]$ (proved, both fields):** $\deg\mathrm{lcm}$ is maximal for $T = \{1, \dots, q\}$, so $W^{\ast}(T) \le \Phi(q) = \sum_{m \le q}\varphi(m) \le \frac3{\pi^2}q^2 + 2q\log q$, and
$$E \ \ge\ (1 + o(1))\,\frac{Y^{1/3}}{8\sqrt{\Phi(q)} + 1}\ \ge\ (1 + o(1))\,\frac{Y^{1/3}}{4.6\,q + 4}\quad(q \ge 2;\ 8\sqrt{\Phi(q)} + 1 = 12.3, 26.3, 46.3, 178.1, 442.4 \text{ at } q = 2, 5, 10, 40, 100),$$
against $5.66q + 6.66$ in h158: linear in $q$ in both, the constant improved, the exponential lcm constant of h155 not relevant.
3. **Exact model with the observed middle coefficients (computed for $q \le 40$):** $W^{\ast}_{\mathbb Q} = \lfloor\Phi(q)/2\rfloor + 1$, constant $8\sqrt{\lfloor\Phi(q)/2\rfloor + 1} + 1 \approx 3.1q$.

So the referee's hope "the constant could drop from $\asymp q$ to $\asymp\sqrt q$ if Lemma Q holds with $W \asymp q$" is refuted: Lemma Q is sharp up to the factor $2$ in $W$ (Corollary 2), and $W^{\ast}$ is quadratic in $q$ for the full period set. A $\sqrt q$ constant would need a different argument than a window on one column.

Hypotheses restated with $W \le \Phi(q) \le 0.31q^2$ (for $q \ge 2$): Lemma 2$_W$'s Taylor range $Y > 1024W^2$ holds for $q < 0.32\,Y^{1/4}$; the bound is $\ge 1$ up to $8\sqrt{\Phi(q)} \le Y^{1/3}$, i.e. $q \lesssim 0.23\,Y^{1/3}$.

## 4. Labels

- Criterion, Lemma A, Lemma B, Corollaries 1–2, monotonicity: proved.
- $W^{\ast}_{\mathbb Q}(\{1..q\}) = \lfloor\Phi(q)/2\rfloor + 1$: computed for $q \le 40$ (needs the non-vanishing of the middle coefficient of $\prod_{2 \le m \le q}\Phi_m$ in general: open).
- $\Phi(q) \sim 3q^2/\pi^2$: recalled.
- Theorem Q with constant $8\sqrt{\Phi(q)} + 1 \le 4.6q + 4$: proved (both fields), from Theorem Q's proof with $W = \Phi(q)$.
- Refutation of the $\sqrt q$ conjecture of section 195: proved (Corollary 2 plus the degree of the lcm).
