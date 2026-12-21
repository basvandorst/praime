# The lowest zero: Miller's theorem, ours, and the price of local data (21 December 2026)

Scope: the class of [gap_cert.md](gap_cert.md) (axioms (A1)–(A4), real archimedean type, GRH). Script: [`price_of_local_data.py`](price_of_local_data.py), floats and Rayleigh–Ritz level only (the LP of `../gap.py` with the radius or the Hecke data per prime as the only change); log in the Validation paragraph. Nothing here is certified; the certified statement stays the one of gap_cert.md.

## 1. The two theorems, stated so that they are not confused again

Both bound the lowest zero **from above**: each says "there is a zero with $|\gamma| < T$". Neither says anything about how low a lowest zero can be (that is 0: any L-function with root number $-1$ vanishes at $1/2$). The phrase "highest lowest zero" means $T_0 = \sup_L \min_\rho |\gamma_\rho|$ over a class, and a theorem of this kind is an upper bound for $T_0$, sharp when a member of the class attains it.

**Miller (Duke Math. J. 112 (2002), arXiv math/0112196; text not in the repo, the referee of 27 November read it in full, I did not).** Under GRH, every automorphic L-function whose functional-equation parameters are real (the "real archimedean type": all $\kappa_j$ real, and the Riemann zeta function with its pole is a member of the class) has a zero $1/2 + i\gamma$ with $|\gamma| \le 14.1347\ldots$, the first zero of $\zeta$. So $T_0 = 14.1347$ for that class, attained by $\zeta$. Bober–Conrey–Farmer–Fujii–Koutsoliotas–Lemurell–Rubinstein–Yoshida (J. Number Theory 147 (2015), arXiv 1211.5996) show that the bound fails for complex type: a self-dual degree-4 L-function with first zero at $14.496$; and that under extra hypotheses every L-function has a zero below $22.661$. Miller's test functions are supported in $[-\log 2, \log 2]$, so no prime enters: the bound uses only the archimedean factor, the conductor and the pole.

**Ours (gap_cert.md, computer-assisted, two ball-arithmetic codes).** Under GRH, every **entire** L-function of real archimedean type with $|\alpha_j(2)| \le 1$ (Ramanujan at the prime 2 only; $|\alpha_j(p)| \le p$ at $3 \le p \le 31$ is automatic by Lemma 0) has a zero with $|\gamma| < 9.225$. So $T_0 \le 9.225$ for that class, and since $L(s, \Delta)$ is a member (Deligne) with first zero $9.2224$, $T_0 \in [9.2224, 9.225)$ under GRH for $\Delta$. The two differences from Miller: the pole is excluded (entire), and one local hypothesis plus the prime terms up to $31$ are used. Section 2 measures what each of the two is worth.

## 2. The price of local data (computed, floats)

$T^{\ast}$(setting) = the smallest $T$ at which the convex certificate exists (LP value $t^{\ast} < 0$), found by bracketing and regula falsi; the extremal data the LP returns are shown. Support $X = 32$ unless stated; basis of $2N+1$ exponentials, $N = 23$ ($16$ at $X = 1.99$). The method's own bias is visible in the first row: with the pole admitted and no prime terms it returns $14.17$–$14.18$ for $\zeta$'s $14.1347$ (the finite basis at $N = 16$; the fixed-data control `truth.py` gives $14.1347$ to four digits at every $X$).

| local data imposed | support $X$ | $T^{\ast}$ (float) | extremal LP data | status |
|---|---|---|---|---|
| control: pole admitted ($\zeta$ in the class), no prime terms | 1.99 | $(14.172, 14.180]$ | shift $0$, $N = 1$ ($= \zeta$) | computed; $\zeta$'s zero is $14.1347$: the basis bias at $N = 16$ is $+0.04$ |
| entire, no prime terms (Miller's support) | 1.99 | $(11.505, 11.546]$ | shift $5.67$ ($0.32$ at $5.5$, $0.68$ at $5.75$), $N = 1$ | computed |
| entire, $\lvert\alpha_j(p)\rvert \le p$ at $p \le 31$ (Lemma 0 only) | 32 | $(9.23, 9.773]$ | at $9.773$: shift $5.75$, $N = 1$ | computed: certificate exists at $9.773$ ($t^{\ast} = -6.5\cdot10^{-2}$); it fails at $9.23$ and $9.225$ (gap_cert.md section 5, certified $B = +1.28\cdot10^{-2}$) |
| Ramanujan at $2$ only, $\lvert\alpha_j(p)\rvert \le p$ elsewhere | 32 | $\le 9.225$ | | certified (gap_cert.md: $B = -1.813\cdot10^{-4}$) |
| Ramanujan at $2$ and $5$ | 32 | $\le 9.225$ | | certified ($B = -1.813\cdot10^{-4}$; also $9.23$ with $-6.28\cdot10^{-4}$) |
| Ramanujan at every $p \le 31$ | 32 | $\le 9.225$ | | certified ($B = -2.053\cdot10^{-4}$) |
| $\Delta$'s Hecke data fixed at every $p \le 31$ | 4 to 32 | $9.2224$–$9.2225$ | ($\Delta$) | computed, fixed-data control `truth.py`; first zero of $L(s,\Delta)$: $9.22237$ |

The thresholds of the Ramanujan rows below $9.225$, and of the rows with $\Delta$'s data fixed at $2$, at $2, 3$, at $2, 3, 5$ and at $p \le 13$, are what the running script computes next (each LP evaluation takes 5–15 minutes on the loaded machine; see Validation). They were not finished when this note was written, so the table carries the certified values of gap_cert.md for them.

Reading:

- **The pole is worth 2.6 units** ($14.17 \to 11.5$): excluding $\zeta$ is the larger part of the gain over Miller. An entire L-function of real type has a zero below $11.55$ with no local information at all; the extremal data are a shift near $5.7$ (between $\Delta$'s $11/2$ and $13/2$) and conductor $1$. Whether this intermediate number is in Miller's paper I could not check (not read); it is not in gap_cert.md, and it is a float result at $N = 16$.
- **The trivial local bound with support 32 is worth at least 1.7 units** ($11.5 \to$ below $9.78$): the prime terms with only $|\alpha_j(p)| \le p$ already bring the threshold under $9.78$, but not to $9.23$ (certified failure there). So the whole of "Miller $14.13 \to$ ours $9.225$" splits as: pole $2.6$, prime terms with trivial bounds $\ge 1.7$, Ramanujan at $2$ the last $\le 0.55$.
- **Ramanujan at 2** is where the certificate reaches the $\Delta$ scale, as section 5 of gap_cert.md found: with it, $T^{\ast} \le 9.225$, and relaxing the radius at $2$ to $1.0366$ is the most the certificate at $9.225$ allows. The exact $T^{\ast}$ with Ramanujan at $2$ alone lies in $(9.2224, 9.225]$ and was not resolved here.
- **Fixing $\Delta$'s own Hecke data** at every $p \le 31$ gives $9.2224$ to four digits at every support from $4$ to $32$ (fixed-data control): with the data given, the convex problem returns $\Delta$'s first zero exactly, the same exactness the Maass study found for conductors and weights. The prime-by-prime curve (data fixed at $2$; at $2, 3$; at $2, 3, 5$; at $p \le 13$) is the part of the run still open.

## 3. What a certified sharpness statement would need

The claim "$T_0 = 9.2224\ldots$ for the class with $|\alpha_j(2)| \le 1$" has two halves.

1. **Lower half, $T_0 \ge 9.2224$ (conditional, essentially done).** $L(s, \Delta)$ is in the class and its first zero is $9.22237\ldots$; this needs GRH for $L(s, \Delta)$ (the class is defined under GRH) and a certified zero count of $L(s, \Delta)$ on $[0, 9.2224]$, which arb's Turing-method zero isolation gives. Label: computed; certifiable with existing tools.
2. **Upper half, $T_0 \le 9.2224 + \varepsilon$ for every $\varepsilon > 0$.** The certificate at $T$ exists for $T > T^{\ast}$; sharpness means $T^{\ast} = 9.2224$ in the limit $X \to \infty$, $N \to \infty$. The table shows $T^{\ast}$ falling from $9.225$ (support 32, Ramanujan at 2) towards $9.2224$ only when $\Delta$'s data are imposed; with Ramanujan at 2 alone the extremal LP data differ from $\Delta$'s at $p \ge 3$ (the LP returns its own $\langle\cos\theta_p\rangle$, printed in the log), so the gap $9.2224$–$9.225$ is real at $X = 32$, not a basis artefact. Closing it needs either (a) more support and more local hypotheses (Ramanujan at every $p$, which the class of automorphic $L$-functions of $\Delta$'s type satisfies but the axiomatic class does not), with a certified LP at each step, or (b) a proof that $\Delta$ is the unique minimiser of the convex problem with the primes given (the uniqueness question of [../../maass/maass.md](../../maass/maass.md) and of `degree1.md`), which no one has. Label: open; (a) is a finite computation per $\varepsilon$, (b) is a theorem that does not exist.
3. **What cannot be fixed by computation.** The certificate is degree-free (Lemma 3 averages over $j$) and never uses that the local roots come from one automorphic object; a sharp $T_0$ for the axiomatic class may therefore sit strictly above $9.2224$ even in the limit, attained by no L-function. Then "sharpness" would mean two different things for the axiomatic class and for the automorphic one, and only the second is $9.2224$.

## Validation

Log of the run: `price_of_local_data.py 32`, started 21 December 2026, under `ulimit -v 1500000; nice -n 10`; the process (`python -u price_of_local_data.py 32`, log `/tmp/claude-1000/s/547778661442/scratchpad/gap/price.log`) was still on its third setting when this note was written; its finished lines are the rows marked computed above. The one-evaluation point at $T = 9.773$ took 153 LP rounds and 275 s; the evaluations near the threshold need up to 300 rounds. The pole control (first row) was run from the same code with `pole=1` and no prime rows.
