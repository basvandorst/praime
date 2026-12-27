# h249 — idea 25: depth-restricted computation trees with floor

Fork h249, 12:12–12:45 UTC 27 Dec 2026. Registered `PREDICTION.txt`
(sha256 `11dcfbef…`) before every run. Files: `tree.py`/`tree.json`,
`bounds.py`/`bounds.json`.

## 1. The model

Input: the integer $Y$. A **depth-one program** is

$$f(Y) = F\bigl(Y,\ \lfloor P_1(Y)\rfloor,\ \dots,\ \lfloor P_k(Y)\rfloor\bigr),
\qquad P_i \in \mathbb{Q}[Y],\ \deg P_i \le d,\quad F \in \mathbb{Z}[y_0,\dots,y_k],\ \deg F \le D .$$

$q_i$ is the lcm of the denominators of $P_i$'s coefficients and $Q = \mathrm{lcm}(q_1,\dots,q_k)$.
Write $m = dD$. Depth $t$ allows floors nested $t$ deep.

Two cost measures are considered, and the difference between them is the
whole result: (i) $k$, the number of floor gates; (ii) $k$ together with the
number of monomials of $F$ and the bit length $b$ of the largest constant.

**Target.** $D(Y) = \sum_{n\le Y} d(n)$ on $1 \le Y \le N$. This is what the hull
actually outputs — the identity $D(Y) = 2\sum_{x\le\lfloor\sqrt Y\rfloor}\lfloor Y/x\rfloor - \lfloor\sqrt Y\rfloor^2$
is itself a depth-one program with $k = \lfloor\sqrt Y\rfloor$ gates (verified, 0 failures of 1999).
$\pi(Y)$ is carried as a secondary target; every statement below holds for it verbatim.

## 2. Theorem Q (structure): depth one is a quasi-polynomial

*Every depth-one program agrees, on each residue class mod $Q$, with a single
polynomial in $Y$ of degree $\le m = dD$.*

**Proof.** Let $P\in\mathbb{Q}[Y]$ have denominator lcm $q$. For $c = a/q$ and $i\ge 1$,
$c\,(Y+q)^i - c\,Y^i = \frac{a}{q}\sum_{j<i}\binom{i}{j}Y^j q^{\,i-j}$, and every term carries
$q^{\,i-j}/q$ with $i-j\ge 1$, so it is an integer. Hence $P(Y+q)-P(Y)\in\mathbb{Z}$ and
$\{P(Y)\}$ depends only on $Y \bmod q$. On the class $Y\equiv r$ we may write
$\lfloor P_i(Y)\rfloor = P_i(Y) - \varepsilon_{i,r}$ with $\varepsilon_{i,r}$ constant, a polynomial of degree
$\le d$. Substituting into $F$ gives a polynomial of degree $\le dD$. $\square$

Checked on $f(Y)=\lfloor Y/3\rfloor^2 + Y\lfloor Y/4\rfloor$ over $[0,1200)$: third finite
differences along the classes vanish for **every** class mod 12 (0 of 12), and
do **not** vanish for 6 of 6 classes mod 6 or 4 of 4 mod 4 — so $Q=12$ is minimal,
as Theorem Q predicts ($q_1=3$, $q_2=4$).

## 3. Theorem T (lower bound): the period must be of order $\sqrt N$ at least

*If a depth-one program satisfies $f(Y)=D(Y)$ for all $1\le Y\le N$, then
$Q \ge N/8$ or $Q \ge \sqrt N/(c_m\log N)$ with $c_m = 3\cdot 2^{m+1}m^2$. In both cases
$Q = \Omega_m\!\left(\sqrt N/\log N\right)$.*

**Proof.** Fix a class $r$ and put $h_r(t) = f(r+tQ)$, a polynomial of degree $\le m$
in $t$ by Theorem Q, with $T+1 \ge N/Q$ values available. Its first difference

$$W_r(t) \;=\; h_r(t+1)-h_r(t) \;=\!\!\sum_{r+tQ < n \le r+(t+1)Q}\!\! d(n)$$

is a polynomial of degree $\le m-1$, integer-valued, and bounded:
pairing each $n$ with its divisors below $\sqrt n$,

$$W_r(t) \;\le\; 2\sum_{x\le\sqrt N}\Bigl(\tfrac{Q}{x}+1\Bigr) \;\le\; Q\log N + 2Q + 2\sqrt N \;=:\; B .$$

*Case $J=0$ (every $W_r$ constant).* Then $D(tQ) = tW$ for $t\le T$. Dirichlet's
elementary bracket $M H_M - M < D(M) \le M H_M$ with $\log M < H_M \le \log M + 1$
gives $W = D(Q) \le Q\log Q + Q$ from $t=1$, and $TW > TQ(\log (TQ) - 1)$ from $t=T$.
Combining, $\log Q + 2 > \log(TQ)$, so $T < e^2 = 7.389$ and $Q > N/8$.

*Case $J\ge 1$.* Let $J\le m-1$ be the degree of some non-constant $W_r$ and expand
in the binomial basis, $W_r = \sum_{j\le J} c_j\binom{t}{j}$ with $c_j\in\mathbb{Z}$, $c_J\ne 0$.
From $c_j = \Delta^j W_r(0)$ we get $|c_j|\le 2^j B$, so

$$|W_r(T)| \;\ge\; \binom{T}{J} - 2^J B\,J\binom{T}{J-1}
\;=\; \binom{T}{J-1}\Bigl[\tfrac{T-J+1}{J} - 2^J B J\Bigr].$$

If $T \ge J + 2^{J+1}J^2B$ the bracket is at least $2^JBJ$, so $|W_r(T)| \ge 2^J B J > B$,
contradicting $W_r \le B$. Hence $N/Q - 1 \le T < J + 2^{J+1}J^2B$, and with
$B \le 3\sqrt N\log N$ for $Q\le\sqrt N$ this gives $Q \ge \sqrt N/(c_m\log N)$. $\square$

**Numerics.** Dirichlet's bracket: 0 failures of 200 000. The window bound $B$:
0 violations, with ratios 0.196, 0.510, 0.838 at $Q = 8, 64, 512$ ($N=2\cdot10^5$) —
tight to within a factor 1.2 at the largest $Q$, so the bound is not wasteful.
Case $J=0$ is far stronger in practice than proved: the largest $T$ with
$D(tQ)=tW$ is **1** at $Q = 16, 128, 1024$, against the proved $T<7.389$.

**Honest limitation.** The $J\ge1$ contradiction is witnessed computationally only
for $J=1$ ($T=12\,500 \ge 4488$ at $Q=16$); for $J\ge2$ the threshold
$2^{J+1}J^2B$ exceeds $N/Q$ at every scale I can reach, so for $m\ge2$ Theorem T
is asymptotic with constants exponential in $m$, verified in the algebra only.
Direct search is much stronger than the theorem: **no** period $Q\le200$ admits a
degree-$\le1$ quasi-polynomial fitting $D$ on $[1,10^4]$, nor on $[1,4\cdot10^4]$
(held out), against $\sqrt N/\log N = 18.9$.

## 4. Theorem U (collapse): depth one is already universal

*Let $n=\lceil\log_2 N\rceil$. The depth-one program with the $n+1$ gates
$\lfloor Y/2^j\rfloor$, $j=0,\dots,n$, and outer polynomial the multilinear extension
computes **any** function $g:[0,N)\to\mathbb{Z}$ exactly.*

**Proof.** $b_j(Y) = \lfloor Y/2^j\rfloor - 2\lfloor Y/2^{j+1}\rfloor$ is the $j$-th binary digit of $Y$,
and it is a $\mathbb{Z}$-linear form in the gate outputs, so no second layer of floors
is used. Every $g$ on $\{0,1\}^n$ equals its multilinear extension
$\sum_{S}c_S\prod_{j\in S}b_j$ with $c_S = \sum_{T\subseteq S}(-1)^{|S|-|T|}g(\mathrm{val}(T))$. $\square$

Verified: $b_j\in\{0,1\}$ and equals the true bit, 0 failures of 2048 and 49 152
($n=8,12$); the extension reproduces $\pi$ **and** $D$ exactly on $[0,256)$,
0 failures each, with 9 gates and outer degree $\le 8$; held out at $n=10$,
0 failures of 1024.

Three consequences.

1. **No gate-count lower bound above $\lceil\log_2 N\rceil+1$ exists at depth one**, for
   any target whatsoever. Idea 25 hoped to count break points against the
   $\asymp Y$ primes; the outer polynomial absorbs all of them.
2. **Depth two is universal a fortiori** — depth-one programs are a subclass.
   The idea's stated killer is correct but fires one level early: the collapse
   is at depth **one**, so there is no depth hierarchy to prove bounds in.
3. The period of the collapse is exactly the table bound:
   $\mathrm{lcm}(1,2,\dots,2^n) = 2^n = N$, matching Theorem T's first case.

## 5. Where the hardness went, and the diagnostic

Universality buys itself a **dense** outer polynomial: 201 of 256 nonzero
monomials for $\pi$, 250 of 256 for $D$ ($n=8$), 877 of 1024 for $\pi$ at $n=10$ —
78–98 %. Charging monomials and constant bits instead of gates turns the model
into sparse arithmetic circuit complexity over $\mathbb{Z}$, which is exactly the wall
section 141 records: no superlogarithmic lower bound is known for any explicit
function in an integer model with division. **Depth is the wrong parameter;
sparsity is the parameter, and it is out of reach.**

What survives is a trade-off with a clean reading. Since $Q \le \prod q_i \le 2^{kb}$,
Theorem T forces $kb \ge \tfrac12\log_2 N - O(\log\log N)$: a depth-one program must
**hard-code constants of total size comparable to $Y$**, i.e. precompute a modulus
of order $Y$ — which is what bit extraction does ($k=n$, $b=n$) and what makes it a
table. Nested floors are the alternative: $r_1 = Y - a\lfloor Y/a\rfloor$ and then
$\lfloor a/r_1\rfloor$ is depth two with a modulus that **depends on $Y$**, manufactured from
$O(1)$-bit constants. That is the Euclid step, and both of our routes use it — the
Farey route is the continued fraction of $Y/x^2$ explicitly, and the hull walk is a
Stern–Brocot descent.

So the toy model's verdict is: *the forced resource is a modulus of order $Y$,
obtainable only by precomputation (a table) or by nesting (Euclid).* This is
consistent with the log's experience that every linearising route bottoms out
(section 270: $x\,A_2(x)^{1/3} = Y^{1/3}$ identically) but does **not** imply it: a toy
model gives a toy verdict, and this one says nothing about $Y^{1/3}$ versus $Y^{1/4}$.

## 6. Registered clauses

P1–P6 **all held**, including both held-out clauses. That is weaker evidence than
it looks and I record it as such: P1–P4 restate theorems proved above, so
confirming them tests the algebra and the code, not the model. The informative
measurements are the two negative searches (no period $\le 200$ at degree 1) and
the monomial densities. Nothing was refuted; what is **owed** is the $J\ge2$ witness
of Theorem T, which no reachable scale supplies.

Literature is recall only (Ben-Or's component bound, integer-RAM lower bounds,
multilinear extension); `references/` holds Bourgain–Watt and Li–Yang alone, and
not Li's computational paper (section 291). Nothing above depends on recall.
