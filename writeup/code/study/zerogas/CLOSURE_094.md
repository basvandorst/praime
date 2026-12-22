# The closure with the cross term (22 December 2026)

Follow-up of [DEEPEN_094.md](DEEPEN_094.md): inside the dip of prime $p$'s wave the real zeros' spacings fluctuate about 15 % less than the closure's dilated independent base, inside the crest more (per-bin differences DATA $-$ SURR of $-0.009$ and $+0.003$, six errors). Code: [`closure_094.py`](closure_094.py) (`level`, `table`, `simA`, `simA2`; outputs `closure_094_*.json`). Same zeros, bins and surrogate as DEEPEN section 3; per-bin errors now by jackknife over L-functions in each arm.

## Two candidate cross terms

**A, composed dilations (proved to first order, refuted).** Let $\rho = 1 + \delta_p$ be $p$'s wave density and $S'$ the summed density excess of the other primes' waves. Nature composes the waves additively in the Jacobian, the closure multiplicatively:

$$s_{\rm data} = \frac{s_{\rm base}}{1 + \delta_p + S'}, \qquad s_{\rm surr} = \frac{s_{\rm base}}{(1 + \delta_p)(1 + S')}, \qquad \frac{s_{\rm data}}{s_{\rm surr}} = 1 + \delta_p S' + O(3).$$

Inside a $p$-bin the other waves' modulation is therefore *amplified* by $1/\rho$ in the data, and

$$\mathrm{Var}_{\rm data} - \mathrm{Var}_{\rm surr} = \mathrm{Var}(S')\,\rho^{-2}(\rho^{-2} - 1) + O(3) > 0 \ \text{in the dip}.$$

Paired simulation (same CUE(400) base, same signs, same $p$-phase in both arms, so only the cross term survives; 50 matrices, $L \approx 10.3$, $p = 2$): dip bins $+0.0070(18)$, $+0.0089(15)$ with the other primes $3, 5$ (first order predicts $+0.0073$); $+0.0147(27)$, $+0.0152(28)$ with $3, 5, 7, 11, 13$ (first order $+0.024$; the short waves of $11, 13$ fall below first order); crest bins $-0.002$ to $-0.007$. The sign is opposite to the data in both dip and crest. A is out.

**B, local level (heuristic, fits).** The real base is more rigid than the sine process by a term that falls with $L$ (DEEPEN section 4). Inside $p$'s bin the other primes' structure is measured against the local density $\rho L/2\pi$, so the base behaves as a spectrum at $L_{\rm loc} = \rho L$:

$$\mathrm{Var}_{\rm data}(\text{bin}) - \mathrm{Var}_{\rm surr}(\text{bin}) = \frac{V(\rho L) - V(L)}{\rho^2} \approx \frac{b\,(\rho - 1)\,L}{\rho^2}, \qquad b = V'(L).$$

The level curve $V(L)$ is read in two ways. (i) From the zeros themselves: $\mathrm{Var}(s)$ of all 706,076 spacings of the five sets in bins of $L = \ln(qt/2\pi)$ (every $L$-bin has the same mix of good and bad primes): $0.1456, 0.1481, 0.1499, 0.1516, 0.1527, 0.1540, 0.1552$ for $L = 9.0$ to $11.4$, a line with $b = 0.00337 \pm 0.00042$ per unit $L$ ($\chi^2$ 0.9/5); (ii) from the exact two-point formula of `lowzero/spacing/level_out.txt`: $b = 0.00211$, and an absolute level $0.010$ above the measured one (the formula is formal at these $L$).

## Table

Measured DATA $-$ SURR against the closures, dip = bins 0 and 7, crest = bins 3 and 4 ($\rho$ as in SURR); $\chi^2$ over the eight bins; "scale" is the best multiple of B(i).

| set, $p$ | $L$ | dip measured | A (sign) | B(i) emp. | B(ii) table | crest measured | B(i) | $\chi^2$ old / B(i) / B(ii) | scale of B(i) |
|---|---|---|---|---|---|---|---|---|---|
| B, 2 | 10.24 | $-0.0086(20)$ | $+$ | $-0.0059$ | $-0.0037$ | $+0.0026(12)$ | $+0.0017$ | 39.6 / 12.5 / 19.5 | $1.53 \pm 0.28$ |
| B, 3 | 10.24 | $-0.0101(19)$ | $+$ | $-0.0081$ | $-0.0051$ | $+0.0023(11)$ | $+0.0023$ | 46.3 / 7.8 / 16.2 | $1.25 \pm 0.20$ |
| B, 5 | 10.24 | $-0.0069(23)$ | $+$ | $-0.0088$ | $-0.0055$ | $+0.0032(14)$ | $+0.0027$ | 27.5 / 8.6 / 10.7 | $0.95 \pm 0.22$ |
| Dn, 2 | 10.68 | $-0.0062(20)$ | $+$ | $-0.0058$ | $-0.0036$ | $+0.0036(12)$ | $+0.0017$ | 22.4 / 4.1 / 8.0 | $1.24 \pm 0.28$ |
| C, 3 | 10.30 | $-0.0086(20)$ | $+$ | $-0.0081$ | $-0.0051$ | $+0.0036(13)$ | $+0.0023$ | 39.4 / 5.0 / 12.4 | $1.24 \pm 0.21$ |
| all | | | | | | | | 175 / 38 / 67 of 40 | $1.22 \pm 0.10$ |

The old closure is excluded ($\chi^2$ 175/40); B with the empirical level has $\chi^2$ 38/40 and a pooled scale $1.22 \pm 0.10$: it carries the shape of the effect in every set and prime, about 80 % of its size; with the formal level curve it carries half. The $p$-dependence (deeper dip for larger $p$: $\rho = 0.87, 0.84, 0.83$ for $p = 2, 3, 5$) is reproduced without a free parameter.

**What it does to round 147's amplitude.** Summed over the bins with their weights, B(i) lowers the within-phase variance by $0.00016$ to $0.00053$, i.e. $1.5$–$4.5$ % of the wave's whole effect on $\mathrm{Var}(s)$ ($0.0099$–$0.0125$): the amplitude would read $0.955$–$0.985$, not $0.94$. The per-phase shape is now explained; the remaining gap between the raw ($0.956$) and regression-matched ($0.940$) amplitudes is not in the shape and still needs the review's remap files (DEEPEN section 5).

## Verdict

- A, the other primes' waves riding on $p$'s dilation as composed maps: **proved to first order and refuted**, wrong sign in dip and crest (paired simulation, two prime sets).
- B, the base's level read at the local $L_{\rm loc} = \rho L$: **computed**, $\chi^2$ 38/40 against the old closure's 175/40, scale $1.22 \pm 0.10$ with the zeros' own level slope $b = 0.00337 \pm 0.00042$. Status of the mechanism itself: **heuristic** (why the finite-$L$ rigidity scales with the local density is not derived; it is what the Bogomolny–Keating structure function does if its $L$ is the local Heisenberg length).
- Open: the missing 20 % (scale $1.22$, two errors), and a derivation of B from the exact two-point function conditioned on the phase of one prime.
