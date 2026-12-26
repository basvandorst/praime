# gapH151 (loops 963-966): referee of h144, the window-variance law of the vertex count (GAP section 179)

Own code: `ref_numbers.py` (quantities from the h144 profile tables, own grouping, own squarefree split, own theta grid), `ref_window.py` (own window measurement, 5 seeds), `ref_sweep.py`/`ref_sweep2.py` (decorrelation audit), `ref_divisor.py` (band-divisor arithmetic over all n), `ref_c1.py` (continuum check of C_1), `ref_profiles.py` (independent plain-loop implementation of the comb-model profiles), `ref_law.py` (five-value decision). Logs: `numbers_1e8.log`, `numbers_1e12.log`, `window_1e8.log`, `sweep.log`, `divisor.log`, `c1.log`, `profiles.log`, `law.log`. The profile tables were read from the h144 scratch folder (`tables_*.npz`, read-only); the model itself (comb model of h131, refereed h136) is not re-refereed here, but its tables were reproduced exactly for 14 directions by an independent implementation (`profiles.log`, max deviation 0).

## 1. Exact couplings: hold (proved; derivation written out)

(i) Band hull of the points $(a, \lfloor Y/a\rfloor + 1)$, which lie on or above the hyperbola $xy = Y + 1$ (equality iff $a \mid Y + 1$). For a primitive direction $v = (q, p^{\prime})$ the lattice lines $p^{\prime}x + qy = N$, $N \in \mathbb Z$, are parallel to $v$; the line of that family tangent to $xy = Y + 1$ touches at $x = \sqrt{(Y + 1)q/p^{\prime}}$ at level $N = 2\sqrt{(Y + 1)qp^{\prime}} = 2\sqrt{n(Y + 1)} =: G_v$, $n = qp^{\prime}$. The first lattice line above the tangent is at $\lceil G_v\rceil$, at distance $\{-G_v\}$ from it: the depth phase $\varphi_v = \{-2\sqrt{n(Y + 1)}\}$ (code: `phases`, sign and $Y + 1$ confirmed). The depth parameter $\lambda_v = 2n^{3/2}/\sqrt{Y + 1}$ also depends on $n$ only. So "same $n$" means **the same product** $qp^{\prime}$ over all primitive directions with that product (the code groups by `np.unique(Q * Pp)`), not the same direction; directions sharing $n$ differ in the shift $s_v = (p^{\prime - 1} \bmod q)/q$ and the position $x_v$. Holds.

(ii) For $n = sm^2$: $2\sqrt{n(Y + 1)} = m\cdot2\sqrt{s(Y + 1)} = m\theta_s$ as real numbers, so $\varphi_{sm^2} = \{-m\theta_s\}$. Exact identity, sign included. Holds.

## 2. Window decorrelation: holds; the brief's objection rests on the wrong window length

The window is $[Y_0, Y_0 + 2\sqrt{Y_0}H]$ in $Y$ (code: `HY = 2 sqrt(Y0) H`), not $H$. With $d\theta_s/dY = \sqrt s/\sqrt{Y + 1}$, one phase sweeps $2H\sqrt s$ cycles (checked exactly: $199.0$ for $n = 1$ at $10^8$, $H = 100$) and two distinct $n, n^{\prime}$ sweep relatively $2H|\sqrt n - \sqrt{n^{\prime}}| \ge 2H/(2\sqrt{n_{\max}}) = H/\sqrt{n_{\max}}$. Measured: among $n \le 0.4T^2$ the minimum relative sweep is $7.36$ cycles at $10^8$ and $1.58$ at $10^{12}$, equal to the note's bound $H/\sqrt{s_{\max}}$; weighting pairs by the rms amplitudes of $S_n$, the weight fraction of pairs with relative sweep below $2$ cycles is $0$ at $10^8$ and $5\cdot10^{-5}$ at $10^{12}$ (below $10$ cycles: $0.11$ %, $0.07$ %). The note's statement "$\ge 100/T$, one cycle for adjacent $s$ at the top of the range at $10^{12}$" is right (the bound is $H/(0.63T) = 1.6$ at $T = 100$).

Residual between classes: with five seeds of my own ($nY = 2000$, $H = 100$, $10^8$) the residual fraction is $-0.086, -0.008, +0.001, -0.042, +0.019$: mean $-2.3$ %, sd $4.2$ %, against a sampling-noise scale $\sqrt{2/nY} = 3.2$ % of the class diagonal. The note's $+5.7$ % (seed 144) and $+2.6$ % ($10^9$) are therefore **sampling noise, not a systematic cross-class term**: the class-coherent formula is exact to within sampling at this level. Holds, stronger than stated.

## 3. Reproduction of the key numbers (own code, h144 tables)

| quantity | h144 | here | agreement |
|---|---|---|---|
| $\mathrm{Var}_{\rm indep}/(T^2\ell)$ at $10^8$ ($= C_1$) | $0.0773$ | $0.0773$ | exact |
| $\mathrm{Var}_{\rm coh}/(T^2\ell^2)$ | $0.0785$ | $0.0785$ | exact |
| same-$n$ factor | $1.016$ | $1.0157$ | exact |
| class-coherent model | $136.90$ (grid $4000$) | $136.896$ (grid $6000$, own split) | exact |
| harmonic gain | $1.366$ | $1.3663$ | exact |
| share $\lambda < 0.5$ of $\mathrm{Var}_{\rm coh}$ | $0.848$ | $0.848$ | exact |
| window $\mathrm{Var}\,R$, $10^8$, $H = 100$ | $143.75$ (seed 144), $136.41$ (145) | $126.1, 137.4, 138.2, 129.9, 138.9$ (seeds 1-5), mean $134.1$ | the formula $136.9$ is within $2$ % of the five-seed mean; the note's "within 5 %" is a one-seed statement |
| same-$n$ diagonal in the window | $97.40$ | $96.8$-$97.9$ | within $1$ % |
| at $10^{12}$: $C_1$, coh, class, gain, share | $0.0757, 0.0839, 0.1277, 1.523, 0.853$ | $0.0757, 0.0839, 0.1277, 1.5226, 0.853$ | exact |

In the window the $\lambda < 0.5$ directions carry $91$-$93$ % of $\mathrm{Var}\,R$ (the harmonic gain sits at small $n$); the note's $85$ % refers to the same-$n$ sum $\mathrm{Var}_{\rm coh}$. Not a conflict; worth one clause.

## 4. The two logarithms: the mechanism holds, two formulas in the note are wrong, the law is $T^2\ell^2$

(a) **Direction count.** Primitive directions $(q, p^{\prime})$ with $q \le p^{\prime} < Sq$, $S = Y^{0.18}$, and $qp^{\prime} = n$ are the divisors $q$ of $n$ in the log-window $(\sqrt{n/S}, \sqrt n]$ of length $\ell = \tfrac12\ln S = 0.09\ln Y$ with $\gcd(q, n/q) = 1$. Their mean over all $n \le N$ is $\sum_q\varphi(q)/q^2$ over the window $= (6/\pi^2)\ell$, **not $\ell$**: measured $\mathbb E\,d_{\rm band} = 1.032, 1.160, 1.273, 1.393, 1.519$ for $n \le 0.4T^2$ at $10^8$-$10^{12}$ against $(6/\pi^2)\ell = 1.008, 1.134, 1.260, 1.386, 1.512$ (and $\ell = 1.66$-$2.49$); the total direction count is $3452$ against $(6/\pi^2)\ell\,n_{\max} = 3446$ at $10^8$ and $38147$ against $38094$ at $10^{12}$. The note's "each $n$ has on average $\ell$ band divisors" and "$\#\{v: \lambda_v \in d\lambda\} = \ell\,dn$" need the factor $6/\pi^2$; its $dn = \tfrac13 2^{-2/3}T^2\lambda^{-1/3}d\lambda$ has the wrong derivative ($n = (\lambda\sqrt Y/2)^{2/3}$ gives $dn = \tfrac23 2^{-2/3}T^2\lambda^{-1/3}d\lambda$). The two errors nearly cancel ($\tfrac23\cdot\tfrac{6}{\pi^2} = 0.405$ against $\tfrac13$), and the quoted $\int\lambda^{-1/3}\sigma^2 = 0.36$ is not reproducible: direct evaluation gives $0.273$ ($10^8$) and $0.291$ ($10^{12}$). Correct formula:
$$C_1 = \frac{4}{\pi^2}\,2^{-2/3}\int_0^\infty\lambda^{-1/3}\sigma^2(\lambda)\,d\lambda = 0.255\int\lambda^{-1/3}\sigma^2\,d\lambda,$$
continuum value $0.0696$ at $10^8$ and $0.0742$ at $10^{12}$ against the measured $0.0773$, $0.0757$: the gap ($11$ % $\to$ $2$ %) is the discreteness of $n = 1, 2, \dots$ (at $10^8$ the directions with $n \le 10$ carry $22$ % of $\mathrm{Var}_{\rm indep}$ and their discrete sum exceeds the continuum by $30$ %; at $10^{12}$ they carry $3$ %). So $C_1$ is **a constant up to a vanishing finite-size term**, limit about $0.074$; "constant $0.0773 \to 0.0757$" in the note is right as a measurement.

(b) **Same-$n$ coherence.** $\mathbb E_n d_{\rm band}^2$ over all $n \le 0.4T^2$: $1.83, 2.42, 3.01, 3.68, 4.54$; ratio $\mathbb E d^2/(\ell\,\mathbb E d) = 1.07, 1.12, 1.14, 1.16, 1.20$ (over $n \le n_{\max}$: $1.28 \to 1.38$), slowly growing, as the note says; the variance-weighted factor $1.016 \to 1.108$ lies $5$-$8$ % below the arithmetic ratio because $\sigma^2$ weights small $n$ (small $d$) more. The note's asymptotic form $\mathbb E d^2 = \tfrac{6}{\pi^2}\ell^2(\ln q_{\min} + O(1))$ is not quantitatively usable here ($1.59$ against $1.83$ at $10^8$, $6.24$ against $4.54$ at $10^{12}$ with $q_{\min}$ at the top of the range): keep it as the recalled asymptotic mechanism (a $\ln q_{\min}$ growth, i.e. the onset of Ramanujan's $\ln^3$), label "recalled, onset not yet in range". Whether the ratio grows like $\ln$ or stays bounded cannot be decided from $10^8$-$10^{12}$ ($1.07 \to 1.20$); the arithmetic says it grows like $(6/\pi^2)\ln q_{\min}$ eventually.

(c) **Which law.** From the five measured $\mathrm{Var}\,V/(T^2\ell^2) = 0.0958, 0.0955, 0.0953, 0.0974, 0.1029$: the spread is $8$ %, while $\mathrm{Var}\,V/(T^2\ell) = 0.159 \to 0.256$ spreads $61$ %; the fitted exponent of $\ell$ in $\mathrm{Var}\,V/T^2$ is $2.15$ (model $R$: $2.43$). Decision: **$T^2\ell^2$ with a slowly rising constant**, not $T^2\ell\times$plateau. The product $C_1\times(\text{same-}n)\times(\text{class})$ reproduces the model's own window variance exactly by construction and the measured $\mathrm{Var}\,V$ to $11$-$20$ % (ratio $0.89 \to 0.80$), as stated.

## 5. Registration: holds

`sha256sum PREDICTION.txt` $= $ `7ddff808…d23c`, equal to `REGISTERED.sha256`. Scratch mtimes (the repo copy has copy-time mtimes): `coh_1e8.log`/`tables_1e8` 00:41:28, `PREDICTION.txt` and `REGISTERED.sha256` 00:42:30, `cohbig_*` 00:42:48-00:43:11, `win_*` 00:43:35-37, `classes_*` 00:44:17-18, `classpred_*` 00:44:40-44. The $10^8$ model computation preceded registration as declared; every window run and large-$Y$ run post-dates it. P1-P5 verdicts as in the note; P2's failed cross part is the harmonic coupling (derived after the fact and confirmed here as the whole of it, residual at noise level).

## 6. Labels and fixes for section 179

Labels in the note are right (couplings proved; decorrelation derived; constants computed; registration honest). Fixes:
1. Replace "each $n$ has on average $\ell$ band divisors" and "$\#\{v\} = \ell\,dn$" by "$(6/\pi^2)\ell$" (primitivity), and $dn = \tfrac13 2^{-2/3}\dots$ by $\tfrac23 2^{-2/3}T^2\lambda^{-1/3}d\lambda$; replace $C_1 = (2^{-2/3}/3)\int\lambda^{-1/3}\sigma^2 = 0.076$ with "$\int = 0.36$" by $C_1 = (4/\pi^2)2^{-2/3}\int\lambda^{-1/3}\sigma^2\,d\lambda$, $\int = 0.27$-$0.29$, continuum $0.070 \to 0.074$, measured $0.0773 \to 0.0757$ (finite-size excess from $n \le 10$).
2. "Within 5 % of the measured window variance" $\to$ "within 2 % of the five-seed mean ($134 \pm 5$); the cross-class residual ($+5.7$ %, $+2.6$ %) is sampling noise (five seeds: $-2.3 \pm 4.2$ %)".
3. Add: in the window the $\lambda < 0.5$ directions carry $91$-$93$ % of $\mathrm{Var}\,R$ ($85$ % refers to the same-$n$ sum).
4. Mark $\mathbb E d^2 = \tfrac{6}{\pi^2}\ell^2(\ln q_{\min} + O(1))$ as recalled asymptotics, not matched in range; the measured $\mathbb E d^2/(\ell\,\mathbb E d) = 1.07 \to 1.20$ (all $n \le 0.4T^2$).
5. Keep "$T^2\ell^2$ law, plateau over $10^8$-$10^{12}$": confirmed (exponent $2.15$); "$T^2\ell\times$plateau" excluded.

Out of scope, noted: the model's own $R$ over-fluctuates against $V$ by $10$-$20$ %, attributed to $\mathrm{Cov}(Q, R) < 0$; the fork h150 on $Q$ is the place to check this.
