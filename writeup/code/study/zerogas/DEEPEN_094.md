# Round 147's 0.94: estimator or arithmetic? (21 December 2026)

Round 147 measured the drop of the unfolded spacing variance per prime dividing the conductor at $0.940 \pm 0.011$ of the wave closure (913 L-functions); loops 16 and 17 showed the Haar gas gives $1.00$ to $1.06$. Script here: [`phasebin_094.py`](phasebin_094.py) (outputs `phasebin_*.json`). Sources: round 147's definitions ([spacing_test.py](../lowzero/spacing/spacing_test.py)), the fiftieth review's remap comparators (`review50/remap_summary.json`), `level_out.txt`.

## 1. What was measured (reconstructed)

Zeros of $L(s,\chi_D)$, $|D| = 400$ to $1300$, heights $100$ to $600$ (sets B, Dn, Fn) and $600$ to $1000$ (C, Bp); unfolded by $u = (\gamma/2\pi)\ln(|D|\gamma/2\pi e)$; per L-function $\mathrm{Var}(s)$ of the nearest-neighbour spacings; an OLS of $\mathrm{Var}(s) - \text{(large-prime terms)}$ on the indicators $\mathbf 1(p \mid D)$ for $p = 2,3,5,7,11,13$; the amplitude $\gamma_V$ is the inverse-variance projection of the three coefficients $p = 2, 3, 5$ on the closure's; error by bootstrap over L-functions. The closure: the zeros with $p$ good are the zeros with $p$ missing re-mapped by $y = x + \frac1\pi\arg(1 - p^{-1/2}e^{i(kx+\phi)})$, $k = 2\pi\ln p/L$, with the base independent of $\phi$.

## 2. The estimator is not the cause (computed)

| comparator (same estimator) | amplitude |
|---|---|
| Haar CUE(300), brute force against the deterministic closure ($p = 2,3,5,13$) | $1.00 \pm 0.05$ |
| GUE spectra with the waves added, full regression pipeline (dry run) | $1.12 \pm 0.10$ |
| real zeros with $p \mid D$ plus a random-phase wave (ADD), regression-matched | $0.985$ |
| real zeros, OLS, 913 L-functions | $0.940 \pm 0.011$ |
| real zeros with $p \nmid D$, true wave removed (REMT) | $0.914$ |

ADD runs the identical pipeline on the identical zeros with independence built in and returns the closure. Below (section 3) the dilation part of the data matches the closure to three digits. So the $0.94$ is a property of the zeros.

## 3. Phase-resolved test (computed; new)

Each spacing of the with-$p$ zeros gets the phase $\psi = t\ln p + \pi(1-\chi_D(p))/2$ of $p$'s wave at its midpoint and the wave's local density $\rho(\psi) = 1 - (k/\pi)\,\mathrm{Re}\,z/(1-z)$, $z = p^{-1/2}e^{i\psi}$; eight phase bins. Comparator SURR: the real missing-$p$ zeros of the same set re-mapped by the wave with four random phases (the closure on the real base). Null: the missing-$p$ zeros binned by the same formula (no wave): flat, as it must be.

- **Mean spacing per bin** follows $1/\langle\rho\rangle$ in data and surrogate alike; the between-bin part of $\mathrm{Var}(s)$ agrees to $10^{-4}$ in all five cases ($0.00680/0.00679$, $0.01024/0.01029$, $0.01133/0.01136$, $0.00627/0.00628$, $0.01017/0.01020$). The dilation is exact.
- **Variance within a bin** is less modulated in the data than in the surrogate. Excess of the bin variance over the set's within-bin mean, data divided by surrogate:

| set, $p$ | dip bins ($\rho \approx 0.83$–$0.88$) | crest bins ($\rho \approx 1.05$–$1.09$) | dip difference data $-$ surr (sd) | total $\mathrm{Var}$ data $-$ surr |
|---|---|---|---|---|
| B, 2 | $0.84$ | $0.85$ | $-0.0087$ ($0.0029$) | $+0.0001$ |
| B, 3 | $0.83$ | $0.81$ | $-0.0099$ ($0.0030$) | $-0.0008$ |
| B, 5 | $0.84$ | $0.83$ | $-0.0068$ ($0.0031$) | $-0.0001$ |
| Dn, 2 | $0.88$ | $0.87$ | $-0.0063$ ($0.0029$) | $+0.0003$ |
| C, 3 | $0.83$ | $0.84$ | $-0.0086$ ($0.0034$) | $+0.0005$ |

Combined $z \approx -6$ for the dip, the crest positive in all five ($+0.003$). The totals in the last column compare two different L-function populations (confounded by the other primes; the regression of round 147 removes that), so they are not the amplitude; the per-bin shape is population-free. Caveat: with four phases spaced by $\pi/2$, surrogate bins of equal parity share spacings ($\pm 0.001$ parity split, visible in the null); the dip bins 0 and 7 have opposite parity and agree.

So the base is not independent of the wave: where $p$'s wave stretches the zeros, their spacings fluctuate $15$ % less than a dilated independent base; where it compresses them, $15$ % more.

## 4. Why (heuristic, half the size)

The real base is not the sine process: $\mathrm{Var}(s)$ lies below the sine value by a term that shrinks with $L$ (`level_out.txt`: $0.1570, 0.1599, 0.1617, 0.1633$ at $L = 8.3, 9.4, 10.2, 11.0$), carried by the other primes' waves. Those waves are dilated along with everything else, so inside $p$'s dip the base behaves like a spectrum at $L_{\rm loc} = \rho L$. At $L = 10.23$: dip $\rho = 0.871 \Rightarrow L_{\rm loc} = 8.9$, level $-0.0032$, divided by $\rho^2$: $-0.0042$ against the measured $-0.0087$; crest $\rho = 1.056$: $+0.0010$ against $+0.0032$. Right sign in both, one third to one half of the size. This is exactly the cross term the closure drops (the dilation of the other primes' dilations), and it is what the exact two-point function with bad primes contains: round 147's variant "law2" (exact Bogomolny–Keating two-point change through the second-order formula) gives the regression-matched amplitude $0.905$; with that formula's known $15$–$30$ % overshoot, $0.92$–$0.93$, against $0.940 \pm 0.011$.

## 5. Verdict

- Not the estimator (computed, four comparators).
- Arithmetic: the zeros' response to one prime's wave is not a dilation of an independent base; the within-phase variance modulation is $0.83$–$0.88$ of the closure's, at six errors, in the same direction at $p = 2, 3, 5$ and in two height bands (computed).
- Mechanism: the other primes' waves ride on $p$'s dilation; gives the sign and a third to a half of the size; the exact two-point function gives the full size within its own error (heuristic, consistent, not proved).
- Open: a closure with the cross term (re-map the base by $p$'s wave *and* rescale its local $L$) and its exact per-bin prediction; the review's per-L-function remap files are not in the repo, so the raw ($0.956$ vs $0.939$) and regression-matched ($0.985$ vs $0.940$) gaps cannot be reconciled here.
