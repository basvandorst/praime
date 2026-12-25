# z_farfield: the class-3 far field of the thinning rule at 4x the referee's statistics (registered, fresh cell)

Question (KNOTS 10m, 10n): class-3 bins r in [4.49, 6.35] were about +0.035 above the thinning prediction on the referee's cell (1 s.e. each), and 10m had two far-field misses of 0.04. Structure or noise?

## 1. Hypotheses, with numbers (computed / derived)

(a) **b-family Hardy-Littlewood correction above level 31.** The b = 3, 5, 7 shift families (10b) are already inside the thinning prediction, because the sieved reference has the same shift geometry. What the reference lacks is the HL local factor for primes q > 31. From 10l the prime / level-31 ratio of the family terms is about 1.015 (the full prime / level-7 ratio is 1.03-1.06, of which the 31/7 step is 1.045); the data-free estimate sum_{q>31} 1/q^2 = 0.006 is smaller still. Applied to the predicted bin values: class 1 wide A (b = 5 bump, V = +0.06 to +0.10): at most +0.0015 per bin; class 3 wide A (no b-family of class 3 there): < 0.0005; class 3 wide B (b = 7 bump, V = +0.05-0.06): at most +0.001; class 1 wide B: < 0.0005. *(derived from 10l; computed)*

(b) **Window effect of the reference at r > 4.** None in the rule itself: the reference is the exact integer set of the window, not an asymptotic, so the Gauss expansion's dual-point count enters prediction and truth alike. The only finite-size term is the non-independence of primality and symbol inside the reference, i.e. (a). *(proved: the reference is exact)*

(c) **Noise.** The earlier excesses were +0.004, +0.045, -0.006 (cell A), -0.012, +0.026, +0.006 (cell B), +0.040, +0.033, +0.038 (referee cell E) at 0.035-0.045 s.e. per bin: 1 s.e. each, not consistent across cells.

Registered prediction: (c), i.e. the class-3 excess in wide A within +-0.02 of zero.

## 2. Registered test (PREDICTION.txt, sha 4783e099..., written before any prime symbol of the cell)

Cell [1300000, 1500000), x_c = 1.4e6, never used for a profile. Reference J = 15282, primes P = 7061, delta = 0.46205. Bins 24-30 of the 1/6-octave grid, 2500 odd squarefree moduli per bin and class (17500 per class, 4x the referee's 2500 per wide bin... per bin the same 2500, pooled over 3 bins: 7500 per wide bin). Error: 16-group delete-one jackknife over the primes. `farfield.py` (both stages), `pred_c{1,3}.json`, `meas_c{1,3}.json`, logs.

| bin | r | V1 pred | V1 meas +- se | pull | V3 pred | V3 meas +- se | pull |
|---|---|---|---|---|---|---|---|
| 24 | [4.00, 4.49) | -0.025 | -0.034 +- 0.031 | -0.3 | -0.049 | -0.040 +- 0.042 | +0.2 |
| 25 | [4.49, 5.04) | +0.096 | +0.091 +- 0.034 | -0.1 | -0.034 | +0.022 +- 0.037 | +1.5 |
| 26 | [5.04, 5.66) | +0.078 | +0.089 +- 0.040 | +0.3 | -0.047 | -0.030 +- 0.035 | +0.5 |
| 27 | [5.66, 6.35) | -0.001 | +0.017 +- 0.024 | +0.7 | -0.010 | -0.025 +- 0.035 | -0.4 |
| 28 | [6.35, 7.13) | -0.013 | +0.014 +- 0.026 | +1.0 | +0.060 | +0.079 +- 0.032 | +0.6 |
| 29 | [7.13, 8.00) | +0.005 | -0.010 +- 0.045 | -0.3 | +0.050 | +0.037 +- 0.046 | -0.3 |
| 30 | [8.00, 8.98) | -0.028 | -0.033 +- 0.045 | -0.1 | +0.008 | +0.044 +- 0.043 | +0.8 |
| wide A | [4.49, 6.35) | +0.058 | +0.066 +- 0.014 | +0.5 | -0.030 | -0.011 +- 0.020 | +0.9 |
| wide B | [6.35, 8.98) | -0.012 | -0.010 +- 0.022 | +0.1 | +0.039 | +0.053 +- 0.020 | +0.7 |

Verdicts:
- Clause 1 (class-3 excess in wide A within +-0.02): excess = **+0.019 +- 0.020**: PASS, by 0.001. The "+0.02 to +0.05 structure" branch is not selected, but it is not excluded either (the measurement sits on the boundary).
- Clause 2 (class-1 wide A, both classes wide B within +-0.025): +0.008, +0.002, +0.014: PASS 3/3.
- Clause 3a (at least 12 of 14 bins within 2 jackknife s.e.): 14/14, PASS. Clause 3b (bumps above neighbours): class-1 b = 5 bins 25-26 (+0.091, +0.089 vs -0.034, +0.017): yes; class-3 b = 7 bins 28-29: bin 28 yes (+0.079), bin 29 (+0.037) is below bin 30 (+0.044 +- 0.043): FAIL in the strict reading (the pooled 28-29 value +0.058 is above both neighbours). Tally: 4 of 5 sub-clauses.

## 3. Pooled over four cells (computed, not registered as such)

Class-3 excess in [4.49, 6.35], inverse-variance weighted: cell A +0.014 +- 0.023, cell B +0.007 +- 0.024, referee cell E +0.037 +- 0.019, this cell +0.019 +- 0.011 (wide-bin jackknife 0.020; the per-bin pooling gives the same within 0.001): **mean +0.021 +- 0.011, 2.0 s.e.** Class 1 in the same band: +0.008 +- 0.014 here, no sign pattern earlier. Reading: the far field of class 3 in [4.5, 6.35] is consistent with the thinning rule within the registered +-0.02, and a residual positive offset of about +0.02 remains at 2 s.e. after four cells. Neither hypothesis (a) nor (b) can produce it (both < 0.002). If it is real it is a term outside the rule, of size 0.02 where V_pred is -0.03 to -0.05 (i.e. the class-3 far dip is 40 % shallower than thinning says). The cheap decisive test: four more cells, wide A, class 3 only (2 min per cell): the pooled s.e. would drop to 0.007.

Not significant at the registered level; recorded as an open percent-level item, not as structure.

## 4. The complete 10m sentence (ready to paste)

**Rule (complete statement).** Let $W = [x_1, x_2)$ be a cell with centre $x_c$ and width $h = x_2 - x_1$ (here $h/x_c$ between $0.08$ and $0.33$), $\mathcal P$ the primes $p \equiv 1 \pmod 4$ in $W$, $P = |\mathcal P|$, and $\mathcal R$ the integers $n \equiv 1 \pmod 4$ in $W$ with no prime factor $\le 31$ and $n$ not a perfect square, $J = |\mathcal R|$, $\delta = P/J$. For an **odd squarefree** modulus $k$ (a single $k = s^2$ in a bin destroys the statistic, since its column is $\approx J$) write $S_{\mathcal A}(k) = \sum_{n \in \mathcal A}(n/k)$ with the Jacobi symbol, $r = k/x_c$, $c = k \bmod 4 \in \{1, 3\}$. Bin $r$ in sixths of an octave, $[0.25\cdot 2^{j/6}, 0.25 \cdot 2^{(j+1)/6})$, $j = 0, \dots, 30$; values quoted for the peak carry their bin (the class-1 peak is $+0.10$ to $+0.13$ in the bin $[1, 1.12)$ and $+0.42$ to $+0.46$ for $k$ inside $W$). Then, with $\mathbb E_k$ the mean over the odd squarefree $k \equiv c \pmod 4$ of a bin (the same moduli on both sides),
$$\mathbb E_k\Big[\frac{S_{\mathcal P}(k)^2 - P}{P}\Big] = \delta\,\mathbb E_k\Big[\frac{S_{\mathcal R}(k)^2 - J}{J}\Big] + E(r, c),$$
where the only number taken from the primes on the right is $P$. The error model is the delete-one jackknife over 16 interleaved groups of the primes (s.e. $0.02$–$0.05$ per bin at $2500$ moduli; the $k$-sampling error is common to both sides and is not counted). Registered tests: 62/62 bins at $[1.05\cdot10^6, 1.2\cdot10^6)$ (10m), 61/62 within 2 s.e. at $[2.4\cdot10^6, 2.6\cdot10^6)$ with independent code (10n), 14/14 far-field bins at $[1.3\cdot10^6, 1.5\cdot10^6)$ (this note); $|E| \le 0.065$ in every bin tested, mean residual not resolved from zero, one open item: the class-3 band $r \in [4.5, 6.35]$ is $+0.021 \pm 0.011$ above the rule pooled over four cells.

## 5. Proposition (final form of THEOREM.md's statement)

**Proposition (thinning law at level 31).** In the setting above, for $r \in [0.25, 9]$, both classes, and $3.5\cdot10^5 \le x_c \le 2.5\cdot10^6$: $V_{\mathcal P}(r, c) = \delta\,V^{(31)}_{\mathcal R}(r, c) + E(r, c)$ with $|E| \le 2\,\varepsilon_{\rm jk}(r, c) + \varepsilon_{\rm sys}$, $\varepsilon_{\rm jk}$ the prime jackknife s.e. of the left side, and $\varepsilon_{\rm sys} \le 0.01$ on average over the bins, $\le 0.02$ in any band of three bins (the class-3 far band being the extreme case), $\le 0.01\,|V|$ at the peak (10l). Labels: the Gauss expansion, the dual-square formula, the shift identity and the class splits are proved; the prime number theorem in progressions, reciprocity, Mertens and Parseval are literature; the Hardy–Littlewood pair conjecture enters in four places (square shifts, folded Goldbach, core cross terms, $F_{\rm sm}$) and is the content of the thinning step; the level $31$ and the sizes of $E$ are empirical. Status: a registered empirical law with every constant derived; not a theorem.
