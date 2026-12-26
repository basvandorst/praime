# gapH141 (loops 913–918): the residual $Q = (V - \mu) - R$ after the response law

Convention of h100/h131/h136: band $Y^{0.41} < x \le \sqrt Y$, directions with $\lambda_v \le 40$ fixed from $Y_0$, $V$ exact, $R(Y) = \sum_v [(f_v(\varphi_v) - \bar f_v) - \kappa_v(m_v(\varphi_v) - \bar m_v)]$ with the law $\kappa_v = c'(\lambda_v/2)^{1/3}$ (no fitted parameter). Within each sample $V$ and $R$ are centred by their sample means ($\mu$ differs from the law by a finite-size factor; the end term $1 - c'$ drops out). $T = Y_0^{1/6}$. Scripts: `resid.py` (random $Y$ at one scale), `spectrum.py` (2048 consecutive $Y$), `spec2.py`, `deep.py`, `moments.log`. Predictions registered in `PREDICTION.txt` (sha256 in `REGISTERED.sha256`, 00:27 UTC) before the fresh runs (seeds 1411–1413, consecutive start 100047001).

## 1. Random $Y$ (computed)

| $Y_0$ | $n$ | sd $V$ | sd $R$ | sd $Q$ | sd $Q/T$ | sd $Q/$sd $V$ | kurt $Q$ | $M_6/{\rm sd}^6$ | skew $Q$ | $\max\lvert u\rvert$ | corr$(Q, R)$ | corr$(Q, P)$ | corr$(V, R)$ | slope $V$ on $R$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $10^8$ | 2000 | 11.35 | 11.71 | 5.16 | 0.240 | 0.455 | 3.05 | 17.9 | $-0.05$ | 4.41 | $-0.29$ | $+0.30$ | 0.900 | 0.87 |
| $10^9$ | 1000 | 18.39 | 19.69 | 8.14 | 0.258 | 0.443 | 3.40 | 21.8 | $-0.21$ | 3.97 | $-0.36$ | $+0.32$ | 0.911 | 0.85 |
| $10^{10}$ | 300 | 32.09 | 35.61 | 12.58 | 0.271 | 0.392 | 3.47 | 26.9 | $-0.49$ | 4.11 | $-0.44$ | $+0.32$ | 0.936 | 0.84 |

For comparison $V$ itself: kurtosis $3.10, 2.78, 3.08$, $M_6/{\rm sd}^6 = 16.1, 11.9, 15.8$, skew $+0.04, -0.09, +0.13$ (Gaussian $3$, $15$).

Identity check (h137): $(V - \mu_{\rm law}) - [\sum_e (1 - \kappa_e K_e) + 1 - c']$ has mean $0.59, 0.61, 0.62$ and sd $0.049, 0.042, 0.035$ at the three scales (a constant offset from the band's finite size; the fluctuating part is below $0.05$). corr$(Q, \sum_e(1 - \kappa_eK_e) - R) = 0.973, 0.994, 0.999$.

## 2. Spectrum over 2048 consecutive $Y$ at $10^8$ (computed)

corr$(V, R) = 0.82$, corr$(Q, R) = -0.25$; sd $Q = 4.86$, sd $V = 8.16$. Power split (share of total): $V$: low (period $> 1000$) $0.42$, depth band ($300$–$1000$) $0.39$, high (period $< 300$) $0.19$; $Q$: $0.13$, $0.30$, $0.58$. In the high band $Q$ carries $1.05$ times the power of $V$ (all of it: $R$ has no content there, its shortest period being the shortest depth period $\sqrt{Y/n_{\max}} \approx 305$); in the depth band $Q$ keeps $0.18$ of $V$'s power ($0.17$ after regressing $R$ out). At $R$'s three strongest lines (bins 3, 2, 1: periods $683, 1024, 2048$) $S_Q/S_R = 0.17, 0.08, 0.07$ and $S_Q/$local median $= 5.9, 1.8, 1.1$; restricted to the depth band (bins $\ge 4$): bins 3, 4, 6 (periods $683, 512, 341$): $S_Q/$median $= 8.3, 1.7, 0.4$, $S_Q/S_R = 0.17$–$0.18$ at all three. So $Q$ retains a fixed $17$ % of every line's power (amplitude $0.41$), not just the bin-3 line.

Deep directions (`deep.py`): hull edges with $\lambda > 40$ (outside the model of $R$) number $0.8$ and $3.4$ per hull at $10^8$, $10^9$ (sd $1.1$, $2.5$); their weight sum has sd $1.2$, $2.9$, carries $1.1$ %, $2.8$ % of ${\rm Var}\,V$ and correlates $+0.34$, $+0.52$ with $Q$; removing it lowers sd $Q$ from $5.11$ to $4.82$ and from $8.06$ to $7.03$. So $Q$ is not the model's $\lambda$-truncation; its high-frequency content comes from the $\lambda \le 40$ directions' exact-minus-averaged terms (the comb offsets $\theta_v$ vary with $Y$ at the mixed-mode periods $x_v/\gcd(k_2, q)$ of section 165, which can be short).

## 3. Registered predictions

| | prediction | outcome |
|---|---|---|
| P1 | sd $Q/T$ scale-independent within $15$ %, in $[0.30, 0.55]$ | **half**: $0.240, 0.258, 0.271$ (ratio $1.13$ over two decades, within $15$ %), but below the predicted range; the brief's $0.44\,{\rm sd}V/T$ was computed with the $z = Y^{1/3}$ band's ${\rm sd}V/T \approx 0.9$; at this band ${\rm sd}V/T = 0.53$–$0.69$ and ${\rm sd}Q/{\rm sd}V = 0.46, 0.44, 0.39$ |
| P2 | Gaussian tails: kurtosis in $[2.7, 3.3]$, $\max\lvert u\rvert \le 4.5$ | **holds at $10^8$ only**: kurtosis $3.05, 3.40, 3.47$; $\max\lvert u\rvert = 4.41, 3.97, 4.11$; skew $-0.05, -0.21, -0.49$: a growing left tail ($M_6/{\rm sd}^6 = 17.9, 21.8, 26.9$ against $15$) |
| P3 | corr$(Q, R) \in [-0.30, 0]$ | **holds at $10^8$ only**: $-0.29, -0.36, -0.44$; slope of $V$ on $R$ $0.87, 0.85, 0.84$ (the law $\kappa$ over-subtracts by about $15$ %, as the displacement coefficient $-0.76$ of h136 item 3 says) |
| P4 | $S_Q/$median $< 3$ at $R$'s three strongest lines | **fails for the strongest line** ($5.9$; $8.3$ in the depth-band version), holds for the other two; $Q$ keeps $17$ % of each line's power |
| P5 | corr$(Q, \sum_e(1 - \kappa_eK_e) - R) > 0.95$; identity residual sd $< 1$ | **holds**: $0.973, 0.994, 0.999$; sd $0.05, 0.04, 0.03$ |

## 4. Reading (computed, labelled)

$Q$ is about $0.4$–$0.45$ of ${\rm sd}\,V$ at all scales and of order $T$ (sd $Q/T$ drifting up slowly, $0.24 \to 0.27$). It is not white: $13$ % low, $30$ % depth band (a fixed $17$ % of each depth line's power), $58$ % at periods below $300$ where it is all of $V$. Its tails are heavier than Gaussian and skewed left at $10^9$–$10^{10}$ (kurtosis $3.4$–$3.5$, sixth moment $1.5$–$1.8$ times Gaussian), while $V$ itself stays Gaussian: the response law removes the Gaussian depth channel and leaves a non-Gaussian remainder plus about $15$ % of the depth channel (the mean-field coefficient is $0.85$, not $1$). Deep ($\lambda > 40$) edges account for $6$–$13$ % of sd $Q$.

## 5. Task B: what the every-$Y$ statement needs now (derived)

$V - \mu = R(Y) + Q(Y) + O(1)$ exactly (section 172 for the identity, $R$ the $\theta$-averaged part, $Q$ the exact-minus-averaged part $\sum_v [E_v(1 - \kappa_vK_v) - r_v(\varphi_v)]$ plus the $\lambda > 40$ edges). $R_{\rm smooth}$ is $\ll Y^{\theta + \varepsilon}$ at every $Y$ by Theorem H (sections 159, 162, 168) modulo R1, R2; $R_{\rm arith}$ (Kloosterman fractions, $16$–$21$ % of $R_{\rm smooth}$) and $Q$ are open. If $Q$ is sub-Gaussian at order six over integer windows, Theorem E's argument (section 133) applies to $Q$ alone word for word: the every-$Y$ law with the exact constant follows from one sixth-moment bound $\mathbb E_W(Q - \mathbb E_WQ)^6 \le K_6T^6\ln^{5 - \varepsilon}$, because the exceptional count per dyadic block is $\ll T^{6 - 2k}\ln^{-2k}$ at $k = 3$ regardless of which $T$-sized quantity carries the moment. What changes relative to K$_6$ for $V$: (i) the pure (depth-phase) modes are gone from the moment, so the shifted-convolution sums of $d(n)$ with a linear twist (SC$^{\ast\ast}$, section 100) no longer appear; (ii) each term of $Q$ is mean-zero conditional on its depth phase, so the moments of $Q$ are moments of the shift-coupled part only: at fixed $(q, a)$ the floor-twisted sum of sections 156/161, i.e. the joint discrepancy of $(p' \bmod q, \lfloor G\rfloor \bmod q)$, and its second moment over $Y$-windows is exactly $M_R^{\rm hyp}$ in phase form (sections 137, 139; data-supported, open item 2 of the locator note); the sixth moment is the six-fold correlation of these mixed-mode phases $e(2a\sqrt{\sigma}\,\cdot)$ with $a = k_1q + k_2\bar p' \ne k_1q$, whose near-resonances are the Farey-neighbour families of section 137 (harmless by size) and the lockstep fibres of section 139. Nothing in the earlier K$_6$ analysis becomes a theorem by this split; what is gained is that the moment hypothesis now concerns the mixed modes only, whose second moment is the one open item already named, while the pure modes are handled deterministically. The measured sixth moment of $Q$ ($1.2$–$1.8$ times Gaussian at $10^8$–$10^{10}$, left-skewed) is what K$_6$ for $Q$ must accommodate; it is still $O(1)\cdot T^6$ in the data.

Labels: section 1–3 computed (registered); section 4 computed; section 5 derived.
