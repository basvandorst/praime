# Round 182: the entropy of the loop's next gap, the third constant

**In short.** Round 52: the entropy of the next prime gap is $\log_2(e\lambda) - K/\ln 2$ bits at leading order, $K = 0.762747$. Derived here before the count: in the loop of a class modulo $q$ the same form holds with $\lambda$ unchanged (the sparser density and the coarser grid cancel) and a constant

$$K_q = K + \sum_{p \mid q,\; p \text{ odd}} \frac{p-2}{p-1} \ln\frac{p-1}{p-2},$$

so a class modulo 3 has exactly half a bit less gap entropy than the primes, a class modulo 10 has 0.311 bits less, modulo 7 0.219 less, modulo 30 0.811 less, the same in every class ([round182.txt](../../../data/study/preregister/round182.txt)). Measured in 20 classes at $10^9$ and $10^{12}$: the classes of one modulus agree to 0.0004 bits at $10^{12}$ (R2 passes); the registered finite-$\lambda$ comparator, the discrete leading-order law, was a poor choice and R1 fails for every class *including the primes* (it sits 0.10 to 0.16 bits above the data because its mean gap is $1.10\lambda$ rather than $\lambda$); the follow-up the registration named, the order-2 conditioned gap law on the loop's grid (round 57's comparator), matches every class to 0.0005 bits with mass 1.0000 and mean gap exactly $\varphi(q)\lambda$. R3 (the shifts between loops within 0.02 bits of $(K - K_q)/\ln 2$) holds for modulus 7 and fails for 3, 10 and 30 at both scales (0.02 to 0.08 bits), because the approach to the asymptote is slower on a coarser grid, round 178's lesson again; the deviations shrink from $10^9$ to $10^{12}$ and the order-2 law carries them exactly. Status: computed; the asymptotic constants are a derivation within the Hardy–Littlewood model and are not tested directly at finite $\lambda$ (as round 52's $K$ was not either; round 57 reached it by computing the full law out to $\lambda = 100$).

## Derivation

Loop of class $a$ mod $q$, grid step $s = \mathrm{lcm}(2, q)$, density $1/(\varphi(q)\lambda)$. By the loop principle the leading-order gap law is $P(D) = (\mathfrak S_q(D)/\lambda)\, e^{-D/(\varphi(q)\lambda)}$ on $D = sm$, with $\mathfrak S_q$ the pair singular series whose factors at $p \mid 2q$ are the constants $p/(p-1)$:

$$\mathfrak S_q(D) = A_q \prod_{p \nmid 2q,\; p \mid D} \frac{p-1}{p-2}, \qquad A_q = \prod_{p \mid 2q} \frac{p}{p-1} \prod_{p \nmid 2q} \Big(1 - \frac{1}{(p-1)^2}\Big).$$

The mean of $\mathfrak S_q(sm)$ over $m$ is $A_q \prod_{p \nmid 2q} (1 + \frac{1}{p(p-2)}) = \prod_{p \mid 2q} \frac{p}{p-1} = s/\varphi(q)$ (checked numerically in the validation), which is what makes $\sum_D P(D) = (s/\varphi(q)) \cdot (\varphi(q)\lambda/s)/\lambda = 1$. The entropy is $-\sum P \ln P = \ln\lambda + \mathbb E[D]/(\varphi(q)\lambda) - \mathbb E_P[\ln \mathfrak S_q] = \ln(e\lambda) - K_q$ with, exactly as in round 52,

$$K_q = \mathbb E_P[\ln \mathfrak S_q] = \ln A_q + \sum_{p \nmid 2q} \frac{\ln\frac{p-1}{p-2}}{p-1},$$

since the weighted mean of $\mathfrak S_q \mathbf 1(p \mid m)$ is $1/(p-1)$ times the mean of $\mathfrak S_q$. Subtracting $K$ ($q = 1$) term by term gives the closed form above: $\ln\frac{p}{p-1} - \ln(1 - \frac{1}{(p-1)^2}) - \frac{1}{p-1}\ln\frac{p-1}{p-2} = \frac{p-2}{p-1}\ln\frac{p-1}{p-2}$ for each odd $p \mid q$. Values: $K_3 = K + \tfrac12 \ln 2$, $K_{10} = K + \tfrac34 \ln\tfrac43$, $K_7 = K + \tfrac56 \ln\tfrac65$, $K_{30} = K_3 + K_{10} - K$. The $\lambda$ in $\log_2(e\lambda)$ is the primes' $\lambda$ for every $q$: the loop's gaps are $\varphi(q)$ times longer on a grid $s/2$ times coarser, and $\varphi(q) \cdot 2/s = \prod_{p \mid 2q}(1 - 1/p) \cdot 2 \cdot \ldots$ is absorbed into $A_q$. A quick sanity check: a geometric law with mean $\lambda/3$ grid units (modulus 3) against $\lambda/2$ (primes) differs by $\log_2 1.5 = 0.585$ bits; the singular-series structure brings it to exactly 0.5.

## Results

Code [r182.py](../r182.py) (data, asymptote, discrete law) and [r182b.py](../r182b.py) (order-2 conditioned law) → [r182_q{1,3,7,10,30}_1e9.json](../../../data/study/r182_q3_1e9.json) and the same at 1e12; check [r182_check.py](../r182_check.py).

| sequence | $K_q$ (nats) | asymptote at $10^9$ / $10^{12}$ | $H$ data (mean over classes) | order-2 law | data $-$ order-2 (worst class) | discrete law (registered) | spread of classes at $10^{12}$ |
|---|---|---|---|---|---|---|---|
| primes | 0.762747 | 4.7188 / 5.1306 | 4.66442 / 5.09421 | 4.66467 / 5.09423 | $-0.0003$ / $-0.0000$ | 4.8194 / 5.2153 | – |
| modulus 7 | 0.914682 | 4.4996 / 4.9114 | 4.42775 / 4.86123 | 4.42765 / 4.86109 | $+0.0007$ / $+0.0003$ | 4.5923 / 4.9889 | 0.0003 |
| modulus 10 | 0.978509 | 4.4076 / 4.8193 | 4.32431 / 4.76042 | 4.32418 / 4.76043 | $+0.0009$ / $+0.0002$ | 4.4890 / 4.8883 | 0.0004 |
| modulus 3 | 1.109321 | 4.2188 / 4.6306 | 4.11198 / 4.55313 | 4.11235 / 4.55313 | $-0.0005$ / $+0.0001$ | 4.2757 / 4.6802 | 0.0002 |
| modulus 30 | 1.325083 | 3.9076 / 4.3193 | 3.76925 / 4.21768 | 3.76938 / 4.21755 | $-0.0010$ / $+0.0003$ | 3.9413 / 4.3508 | 0.0004 |

Shifts against the primes, data (predicted asymptotic shift): modulus 7 $-0.237$ / $-0.233$ ($-0.219$); modulus 10 $-0.340$ / $-0.334$ ($-0.311$); modulus 3 $-0.552$ / $-0.541$ ($-0.500$); modulus 30 $-0.895$ / $-0.877$ ($-0.811$). Every shift moves toward its asymptotic value from $10^9$ to $10^{12}$, and the order-2 law gives the finite-$\lambda$ shifts to 0.001 bits.

Readings as registered: R1 fails everywhere (the comparator), R2 passes everywhere, R3 passes for modulus 7 and fails for 3, 10, 30. The named follow-up passes everywhere to 0.001 bits.

## The asymptote checked beyond the data (round 57's method)

[r182c.py](../r182c.py) → [r182c.json](../../../data/study/r182c.json): the order-2 law on each loop's grid at $\lambda = 30, 50, 70, 100$ ($G = 16\varphi(q)\lambda$), its entropy minus $\log_2(e\lambda) - K_q/\ln 2$:

| $\lambda$ | modulus 7 | modulus 10 | modulus 3 | modulus 30 | primes (round 57) |
|---|---|---|---|---|---|
| 30 | $-0.0453$ | $-0.0532$ | $-0.0706$ | $-0.0932$ | $-0.033$ (34.5: $-0.0264$) |
| 50 | $-0.0234$ | $-0.0282$ | $-0.0396$ | $-0.0542$ | $-0.0149$ |
| 70 | $-0.0148$ | $-0.0184$ | $-0.0269$ | $-0.0379$ | $-0.0084$ |
| 100 | $-0.0089$ | $-0.0115$ | $-0.0178$ | $-0.0258$ | $-0.0041$ |

Every column falls like $1/\lambda$ (with $\lambda \times$ difference drifting slowly, $-1.36 \to -0.89$ for modulus 7, $-2.80 \to -2.58$ for modulus 30, as $-1.19 \to -0.41$ for the primes in round 57), so the law tends to the derived asymptote with no sign of an offset; the coarser the grid, the larger the finite-$\lambda$ term, in the order 7 $<$ 10 $<$ 3 $<$ 30 of the density per step. The constants $K_q$ are the limits of the order-2 law; the data agree with that law to 0.001 bits where they exist.

## Lessons

- The discrete leading-order law $\mathfrak S(D) e^{-D/\lambda}$ is not a usable comparator for an entropy: at $\lambda = 21$ its mean gap is $1.10\lambda$ and $\mathbb E[\ln \mathfrak S]$ is 0.67 against the asymptotic 0.76, two $O(1/\lambda)$-size errors that add to 0.10 bits, larger than the whole finite-size effect in the data. It served for the information constants (rounds 178–181) because the log-ratio cancels the exponential; it does not serve where the exponential's shape enters. Round 57 knew this; the registration should have used the order-2 law from the start.
- Finite-size effects scale with the density per grid step, so shifts between sequences on different grids are not asymptotic at $\lambda = 21$ to 28; test shifts with the full law, not with the constants.

## Validation

[r182_check.py](../r182_check.py): (1) $K$ and each $K_q$ from the definition with the primes to $10^6$, equal to the closed form to $10^{-9}$; (2) the entropies of the primes and of the mod-10 class 1 in a sub-window of $2\cdot10^7$ recounted from `sympy.primerange` with a plain-Python Miller–Madow estimator, equal to r182's to $10^{-9}$ bits; (3) the normalisation $\mathrm{mean}_m \mathfrak S_q(sm) = s/\varphi(q)$ by a direct average over $m \le 10^5$ for $q = 3$ (2.9998 against 3) and $q = 10$ (2.4998 against 2.5). The order-2 law's construction was checked in rounds 177 and 180 against exact inclusion–exclusion; here its mass (0.9999) and mean gap ($\varphi(q)\lambda$ to $10^{-4}$) are printed by r182b.
