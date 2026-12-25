# z_pairmaj: the prime pair sum outside the major–major block through $\mathbb E_k[S_k S_k^{\rm maj}]$, derived from the shift families of 10a on the dual side

Fork, 25 Dec 2026, 03:42–04:20 UTC. Scratch only. Files: `pairmaj.py` (per-modulus exact split of the pair term into $2\,\mathrm{pair}_{MN} + \mathrm{pair}_{NN}$, the cross term $S_kS_k^{\rm maj}$, its data-free shift-family prediction, the per-denominator table; `pred` mode computes the prediction without any prime symbol), `pm_A.json` + `pm_A.log` (training cell A, 300 moduli), `pm_Fpred.json` + `pm_Fpred.log` (data-free prediction for the fresh cell), `PREDICTION.txt` + `PREDICTION.sha` (registered before any symbol of a prime of the fresh cell), `pm_F.json` + `pm_F.log` (fresh-cell measurement).

## 1. Identities (proved; asserted per modulus)

Class 1 moduli, primes $p \equiv 1 \bmod 4$ of the cell, $(p/k) = M_p + N_p$ (major-arc part $M_p$ over $A = A(V,T)$, minor part $N_p$), $S = \sum_p (p/k)$, $S^{\rm maj} = \sum_p M_p = (2/\sqrt k)\sum_{m\in A}\chi(m)X(m)$. Then

$$\mathrm{pair} := \frac1P\sum_{p\ne p'}\big[(p/k)(p'/k) - M_pM_{p'}\big] = V_k - \frac{(S^{\rm maj})^2}{P} + \mathbb E_pM_p^2 = 2\,\mathrm{pair}_{MN} + \mathrm{pair}_{NN},$$

$$\mathrm{pair}_{MN} = \frac{S S^{\rm maj} - (S^{\rm maj})^2}{P} - \mathbb E_p[(p/k)M_p] + \mathbb E_pM_p^2,\qquad \mathrm{pair}_{NN} = \frac{(S - S^{\rm maj})^2 - \sum_p N_p^2}{P},$$

and $(S^{\rm maj})^2/P = \mathrm{MM} + \Pi_{\rm maj}$ (10h block plus arc Parseval mass). So the only object of the pair term that is not already in the Farey sentence of loop 183 is the cross term $\mathbb E_k[S_kS_k^{\rm maj}]/P$; given it, $\mathrm{pair}_{MN}$ is data-free, and $\mathrm{pair}_{NN}$ needs in addition $\mathbb E S^2 = P(V+1)$ (the 10m rule).

## 2. Derivation of the cross term (derived; Hardy–Littlewood input)

On an arc $mv = uk + t$ ($\gcd(v,k) = 1$): $\chi_k(m) = \chi_k(t)\chi_k(v)$, so $(p/k)\chi_k(m) = \chi_k\big((p-k)\,tv\big)$ by the shift identity of 10a. For $k \equiv 1 \bmod 4$ the sign is free, $(-1/k) = 1$, and the symbol is $+1$ exactly for the shift family $p - k = \pm c\,j^2$, $c = \mathrm{core}(|t|v)$, $\gcd(cj, k) = 1$; for every other prime it averages to zero over $k$ (the 10a heuristic that gave own$_1$ to $1\,\%$). Since $k \equiv p \equiv 1 \bmod 4$ and $c$ is squarefree, $j$ is even. Hence

$$\frac{\mathbb E_k[S_kS_k^{\rm maj}]}{P} \approx \frac1P\sum_{m\in A}\frac{2}{\sqrt k}\,X^{\rm PNT}(m)\,\mathbb E N_{c(m)}(k),\qquad \mathbb E N_c(k) = \#\{j \text{ even} \ge 2,\ \varepsilon = \pm 1:\ k + \varepsilon cj^2 \in [x_1,x_2)\}\cdot\frac{2}{\ln x_c}\cdot\prod_{q\mid c,\ q\ \mathrm{odd}}\frac{q}{q-1}\,[q \nmid k],$$

with $X^{\rm PNT}(m) = \mathrm{Re}[P\,c_4(u,v)\widehat W(t/(vk))]$ the 10j amplitudes. The singular series of $k + 4ci^2$ averages to $1$ over $k$ at every $q \nmid c$ (its $k$-dependence is the symbol $(-kc/q)$), and to $q/(q-1)$ at $q \mid c$, $q \nmid k$ (zero if $q \mid k$): the mean series is $1$, the per-$k$ factor is kept. Inputs: $x_c$, the window, $P$. No prime symbol.

## 3. Training cell A $[3\cdot10^5, 4\cdot10^5)$, 300 moduli (computed)

| $(V,T)$ | $\mathbb E[SS^{\rm maj}]/P$ meas. | derived (PNT $X$) | derived with measured $X$ | $(S^{\rm maj})^2/P$ = MM + $\Pi_{\rm maj}$ | $\mathbb E[(p/k)M]$ | $\mathbb E M^2$ | pair | $\mathrm{pair}_{MN}$ | $\mathrm{pair}_{NN}$ |
|---|---|---|---|---|---|---|---|---|---|
| 12, 200 | $+0.509 \pm 0.067$ | $+0.695 \pm 0.009$ | $+0.695$ | $0.578$ = $0.286$ + $0.293$ | $0.0088$ | $0.0078$ | $-0.250 \pm 0.094$ | $-0.070 \pm 0.035$ | $-0.111 \pm 0.067$ |
| 24, 400 | $+0.620 \pm 0.073$ | $+0.726 \pm 0.010$ | $+0.728$ | $0.672$ = $0.331$ + $0.342$ | $0.0347$ | $0.0305$ | $-0.322 \pm 0.092$ | $-0.057 \pm 0.036$ | $-0.208 \pm 0.059$ |
| 64, 800 | $+0.766 \pm 0.085$ | $+0.756 \pm 0.011$ | $+0.760$ | $0.824$ = $0.360$ + $0.464$ | $0.1819$ | $0.1613$ | $-0.343 \pm 0.084$ | $-0.079 \pm 0.038$ | $-0.186 \pm 0.043$ |

($V_1 = +0.320 \pm 0.105$ on this sample; $\mathbb E[(p/k)M_p] = 2|A|/k$ to $2\,\%$ as in loop 183.) The derived cross term is within $20\,\%$ at $(24,400)$ ($+17\,\%$, $1.4$ s.e.) and within $2\,\%$ at $(64,800)$; at $(12,200)$ it is $36\,\%$ high ($2.8$ s.e.). Measured and PNT amplitudes give the same prediction, so the mechanism, not the amplitudes, is being tested.

**Structure of the residual by denominator** (at $(24,400)$; measured | derived): $v = 1$: $0.066 \mid 0.128$; $v = 2$: $0.057 \mid 0.116$; $v = 4$: $0.183 \mid 0.282$; $v = 3, 6, 12$ together: $0.145 \mid 0.134$; all other $v$: $0.171 \mid 0.066$. The arcs at $u/v = 0, 1/2, 1/4$ (cores $c = \mathrm{core}(t)$, $\mathrm{core}(2t)$) are over-predicted by a factor $1.7$, the arcs with $3 \mid v$ are right, and the many small arcs ($v = 5, 10, 15, 20, 26, 52, 57, 60, \dots$) are under-predicted by a factor $2$–$3$; the two errors cancel at $(64,800)$ and not at the smaller cutoffs. So the shift-family rule is the right first term but not uniform in $v$: the zero-mean assumption for the non-family primes fails for the lowest frequencies (where $X(m)$ is the window transform itself and the family primes $p = k \pm cj^2$ sit at $pm/k \approx u + cj^2t/(vk)$, correlated with the amplitude), and the high-$v$ arcs carry more than their family count.

## 4. Registered test, never-used cell $[3.4\cdot10^6, 3.6\cdot10^6)$ (class 1, 100 moduli, seed 7)

Registered (`PREDICTION.txt`, sha in `PREDICTION.sha`) before any symbol of a prime of the cell: $\mathbb E[SS^{\rm maj}]/P = +0.304$ ($k$-sampling s.e. $0.039$) at $(24,400)$ and $+0.314$ ($0.040$) at $(64,800)$; clauses: (1) measured within $\pm 25\,\%$ of $0.304$; (2) within $\pm 25\,\%$ of $0.314$; (3) pair term negative at both sets; (4) $v = 4$ arcs measured below the prediction and $v = 3$ arcs within $50\,\%$ of it. Refutation: (1) and (2) both fail.

Measured 03:56–04:00 UTC (`pm_F.log`, `pm_F.json`), $P = 6575$, $V_1 = -0.053 \pm 0.116$ on the 100 moduli:

| $(V,T)$ | predicted | band | measured | verdict |
|---|---|---|---|---|
| 24, 400 | $+0.304$ | $[0.228, 0.380]$ | $+0.224 \pm 0.078$ | **fail** by $0.004$ ($1.0$ s.e.) |
| 64, 800 | $+0.314$ | $[0.235, 0.392]$ | $+0.256 \pm 0.080$ | pass |
| both | pair $< 0$ | | $-0.398 \pm 0.125$, $-0.443 \pm 0.129$ | pass |
| 24, 400 | $v = 4$ below, $v = 3$ within $50\,\%$ | | $v = 4$: $0.080 \mid 0.109$; $v = 3$: $0.005 \mid 0.018$ | half: $v = 4$ yes, $v = 3$ no |

**2 of 4 clauses; no refutation trigger.** The derived cross term is again above the measurement ($+36\,\%$ and $+23\,\%$, $1.0$ and $0.7$ s.e.), with the same pattern as on cell A: the $u/v = 1/2$ and $1/4$ arcs over-predicted ($v = 2$: $0.008 \mid 0.049$; $v = 4$: $0.080 \mid 0.109$), the high-$v$ arcs under-predicted ($v = 14, 44$: $0.013, 0.010$ against $0.002, 0.001$). The split on this cell: $\mathrm{pair}_{MN} = -0.125 \pm 0.054$ / $-0.153 \pm 0.060$ (so $2\,\mathrm{pair}_{MN} = -0.25$ / $-0.31$), $\mathrm{pair}_{NN} = -0.148 \pm 0.111$ / $-0.137 \pm 0.106$; here, unlike cell A, the $MN$ part is the larger half of the pair term.

## 5. Labels and status

§1 proved (identities, asserted per modulus to $10^{-6}$). §2 derived (Hardy–Littlewood first moment of the shift families $p - k = \pm cj^2$, $c = \mathrm{core}(|t|v)$, with the 10j amplitudes; the zero-mean step for the non-family primes is the 10a heuristic). §3 computed: the derived cross term reproduces the measured one to $17\,\%$ at $(24,400)$ and $2\,\%$ at $(64,800)$ on cell A, with a $v$-dependent residual (over by $1.7$ at $v \in \{1,2,4\}$, under by $2$–$3$ at the high-$v$ arcs). §4 registered. What the pair term now is: $\mathrm{pair}_{MN}$ is data-free given this cross term ($-0.06$ to $-0.08$ on A, so $2\,\mathrm{pair}_{MN} = -0.11$ to $-0.16$); $\mathrm{pair}_{NN} = [\mathbb E S^2 - 2\mathbb E SS^{\rm maj} + \mathbb E(S^{\rm maj})^2]/P - \mathbb E N^2$ is then fixed by $\mathbb E S^2 = P(V+1)$, i.e. by the 10m rule, so the Farey sentence closes only together with the sieved-integer side; on its own the Farey side still lacks a derivation of $\mathrm{pair}_{NN}$ ($-0.11$ to $-0.21$ here). Next step: the $v$-dependence of the residual, i.e. the second moment of the shift families against the window transform at $v \in \{1, 2, 4\}$.
