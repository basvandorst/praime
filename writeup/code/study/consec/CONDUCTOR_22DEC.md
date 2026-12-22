# Rounds 190–191: the zero class of the gap law is half the mean log-conductor, and the primes agree

**In short.** (1) For every odd modulus $q$ (and $q = 4$), the gaps divisible by $q$ carry, in the Hardy–Littlewood gap law, exactly

$$\sum_{d \equiv 0\ (q)} S(d)\,e^{-d/\lambda} = \frac{\lambda}{\varphi(q)} - \tfrac12\ln(2\pi\lambda) + \tfrac12\,\big\langle \ln \mathrm{cond}(\chi)\big\rangle_{\chi \bmod q} + o(1),$$

the last term being half the mean of the logarithm of the conductor over the $\varphi(q)$ Dirichlet characters mod $q$ ($= \tfrac12\frac{q-2}{q-1}\ln q$ for prime $q$). Proved relative to Montgomery–Soundararajan's asymptotic $\sum_{d \le H}S(d) = H - \tfrac12\ln H - \tfrac12(\gamma + \ln 2\pi) + o(1)$ by an exact rescaling identity, and checked on the exact law to $7\cdot10^{-4}$ for 13 moduli. (2) Through the pair conjecture this gives the variance of the number $N$ of primes $p \equiv a \ (q)$ in an interval $(x, x+H]$:

$$\mathrm{Var}\,N = \frac{H}{\varphi(q)\,\lambda^2}\Big[\ln\frac{x}{H} + 1 - \gamma - \ln 2\pi + \big\langle\ln\mathrm{cond}(\chi)\big\rangle\Big], \qquad \lambda = \ln x,$$

which is also what the zeros give (Bui–Keating–Smith's variance for one $L$-function of conductor $f$, $h(\ln(X/h) + \ln f - \gamma - \ln 2\pi)$, averaged over the characters with the zeros of different $L$-functions uncorrelated). On the sieve side the conductor term is the shadow of the excluded origin $d = 0$ in the gaps divisible by $q$ (round 189); on the zero side it is the density of zeros of $L(s, \chi)$. (3) Pre-registered on the primes (round 191): at $10^{12}$ with blocks of 1000, the variance of the class counts mod 3, 4, 5, 7 is within $0.2\,\%$ of the formula ($z = 2.1, 0.4, 0.7, 1.4$), and $3$–$8\,\%$ above the formula without the conductor term ($z = 31, 36, 89, 147$); the same at $10^9$ and with blocks of 3000. Status: (1) proved relative to Montgomery–Soundararajan (the constant $-\tfrac12\ln 2\pi$ is theirs); (2) derived from the pair conjecture; (3) computed. The class-by-class statement and the hybrid number-field formula were not found in print (Bui–Keating–Smith state the single-$L$-function case; Baier–Bhandari, [arXiv:2208.07173](https://arxiv.org/abs/2208.07173), the function-field hybrid, whose limit $n - h - 2 + \deg Q$ is the same statement with $\ln x, \ln H, \ln q$ read as degrees and almost all characters primitive).

## The identity

$S(d) = 2C_2\prod_{p \mid d,\ p > 2}\frac{p-1}{p-2}$ on even $d$. For an odd prime $p$ and even $m$: $S(pm) = \frac{p-1}{p-2}S(m)$ if $p \nmid m$, $S(pm) = S(m)$ if $p \mid m$. Let $Z(\lambda) = \sum_d S(d)e^{-d/\lambda}$ and, for a set of odd primes, $Z_0(q;\lambda) = \sum_{q \mid d}S(d)e^{-d/\lambda}$. Then, with $\mu = \lambda/p$,

$$Z_0(p;\lambda) = \sum_m S(pm)e^{-m/\mu} = \frac{p-1}{p-2}\,Z(\mu) - \frac{1}{p-2}\,Z_0(p;\mu),$$

and the same with $Z$ replaced by $Z_0(r;\cdot)$ and $Z_0(p;\cdot)$ by $Z_0(pr;\cdot)$ for $r$ coprime to $p$. Checked numerically to $4\cdot10^{-12}$ ([r190_closed.py](../r190_closed.py)). Iterating, $Z_0(p;\lambda) = (p-1)\sum_{k\ge1}(-1)^{k-1}(p-2)^{-k}Z(\lambda/p^k)$. If $Z(\mu) = \mu - \tfrac12\ln\mu + c + o(1)$, then with $x = 1/(p-2)$, $\sum_{k\ge1}(-1)^{k-1}x^k = x/(1+x) = 1/(p-1)$ and $\sum_{k\ge1}(-1)^{k-1}k\,x^k = x/(1+x)^2 = (p-2)/(p-1)^2$:

$$Z_0(p;\lambda) = \frac{\lambda}{p-1} - \tfrac12\ln\lambda + c + \tfrac12\,\frac{p-2}{p-1}\,\ln p + o(1).$$

(The terms with $\lambda/p^k$ small are outside the asymptotic regime; the Mellin transform of the recursion, $\hat Z_0(s) = \hat Z(s)\,(p-1)p^{-s}/(p-2+p^{-s})$, whose factor is analytic at $s = 1$ and $s = 0$, makes the step rigorous given the asymptotic of $Z$.) Applying the operator to $Z_0(r;\cdot)$ adds $\tfrac12\frac{p-2}{p-1}\ln p$ to the constant of $r$ and divides the linear coefficient by $p-1$: for squarefree odd $q$, $Z_0(q;\lambda) = \lambda/\varphi(q) - \tfrac12\ln\lambda + c + \tfrac12\sum_{p \mid q}\frac{p-2}{p-1}\ln p$. Prime powers: $S(p^k m) = S(pm)$, so $Z_0(p^k;\lambda) = Z_0(p;\lambda/p^{k-1})$, which adds $\tfrac12(k-1)\ln p$ to the constant and divides the linear term by $p^{k-1}$. For $q = 4$: $S(4m) = S(2m)$, $Z_0(4;\lambda) = Z(\lambda/2) = \lambda/2 - \tfrac12\ln\lambda + c + \tfrac12\ln 2$.

**The conductor.** The characters mod $p^k$ of conductor exactly $p^j$ number $p - 2$ for $j = 1$ and $\varphi(p^j) - \varphi(p^{j-1}) = p^{j-2}(p-1)^2$ for $j \ge 2$ (and one of conductor 1). Hence $\langle\ln\mathrm{cond}\rangle_{p^k} = \ln p\,\big[(p-2) + (p-1)^2\sum_{j=2}^k j\,p^{j-2}\big]/\big(p^{k-1}(p-1)\big) = \ln p\,\big[\frac{p-2}{p-1} + k - 1\big]$ (the bracket identity $(p-2) + (p-1)^2\sum_{j=2}^k j p^{j-2} = p^{k-1}\big((p-2) + (k-1)(p-1)\big)$ by induction on $k$), which is twice the constant found above. The character group mod $q$ is the product of the groups mod $p^k$ and the conductor multiplies, so $\langle\ln\mathrm{cond}\rangle_q = \sum_{p^k \| q}\langle\ln\mathrm{cond}\rangle_{p^k}$: the same additivity as the constant. For $q = 4$: $(0 + \ln 4)/2 = \ln 2$. So, for every odd $q$ and for $q = 4$,

$$Z_0(q;\lambda) = \frac{\lambda}{\varphi(q)} - \tfrac12\ln\lambda + c + \tfrac12\langle\ln\mathrm{cond}(\chi)\rangle_{\chi \bmod q} + o(1).$$

**The constant $c$.** Montgomery–Soundararajan ([arXiv:math/0003234](https://arxiv.org/abs/math/0003234)) give $\sum_{k \le h}(h-k)S(k) = \tfrac12h^2 - \tfrac12h\ln h + Ah + O(h^{1/2+\varepsilon})$ with $A = \tfrac12(1 - \gamma - \ln 2\pi)$; differencing, $\sum_{d \le H}S(d) = H - \tfrac12\ln H - \tfrac12(\gamma + \ln 2\pi) + o(1)$, and the exponential smoothing $\int_0^\infty \lambda^{-1}e^{-t/\lambda}(\ldots)\,dt$ turns $-\tfrac12\ln H$ into $-\tfrac12(\ln\lambda - \gamma)$: $c = -\tfrac12\ln 2\pi = -0.91894$. Computed on the exact law: $Z(\lambda) - (\lambda - \tfrac12\ln 2\pi\lambda) = +0.0010, +0.00013, +0.00005$ at $\lambda = 10^3, 10^4, 3\cdot10^4$.

**Check on the exact law** ([r191_zero_class.py](../r191_zero_class.py); singular series by a multiplicative sieve to $1.2\cdot10^6$, $\lambda = 3\cdot10^4$, cutoff $40\lambda$): $c_0(q) = Z_0 - \lambda/\varphi(q) + \tfrac12\ln\lambda$ against $c + \tfrac12\langle\ln\mathrm{cond}\rangle$:

| $q$ | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 21 | 25 | 27 | 33 | 35 | 45 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $c_0$ computed | $-0.6442$ | $-0.3153$ | $-0.1079$ | $-0.0948$ | $0.1603$ | $0.2569$ | $-0.0406$ | $0.1668$ | $0.4898$ | $0.4548$ | $0.4351$ | $0.4961$ | $0.5089$ |
| formula | $-0.6443$ | $-0.3154$ | $-0.1081$ | $-0.0950$ | $0.1601$ | $0.2567$ | $-0.0407$ | $0.1665$ | $0.4893$ | $0.4543$ | $0.4348$ | $0.4954$ | $0.5086$ |

The differences, $+0.0001$ to $+0.0007$, are the $o(1)$ of $Z$ itself at this $\lambda$ ($+0.00005$ for $q = 1$, growing with $\varphi(q)$ because the effective $\lambda$ of the zero class is $\lambda/q^k$).

## The variance of primes in a class in short intervals

Let $N$ be the number of primes $p \equiv a\ (q)$, $(a, q) = 1$, in $(x, x+H]$, $\lambda = \ln x$, $H$ fixed, $x$ ranging over a window where $\lambda$ is nearly constant. Under the pair conjecture the density of pairs $(p, p+d)$ with $p \equiv a$ is $S(d)[q \mid d]/(\varphi(q)\lambda^2)$ ($p + d \equiv a$ needs $q \mid d$; the factor at $q$ in $S(d)$ is already the right one, and the classes $a$ share the pairs equally). Then

$$\mathrm{Var}\,N = \mathbb E N + \frac{2}{\varphi(q)\lambda^2}\sum_{0 < d \le H}(H-d)\,S(d)[q \mid d] - (\mathbb E N)^2,$$

and with $\sum_{d \le t, q \mid d}S(d) = t/\varphi(q) - \tfrac12\ln t + c^{\sharp}$, $c^{\sharp} = -\tfrac12(\gamma + \ln 2\pi) + \tfrac12\langle\ln\mathrm{cond}\rangle$ (the sharp-sum constant, $c$ with $+\tfrac12\gamma$ removed), the integral $\int_0^H(\ldots)dt = H^2/(2\varphi(q)) - \tfrac12(H\ln H - H) + c^{\sharp}H$ gives

$$\mathrm{Var}\,N = \frac{H}{\varphi(q)\lambda^2}\Big[\lambda - \ln H + 1 + 2c^{\sharp}\Big] = \frac{H}{\varphi(q)\lambda^2}\Big[\ln\frac{x}{H} + 1 - \gamma - \ln 2\pi + \langle\ln\mathrm{cond}(\chi)\rangle_{\chi \bmod q}\Big]. \qquad (A)$$

For $q = 1$ and $\Lambda$-weights (diagonal $H\ln x - H$ instead of $H/\lambda$) this is Montgomery–Soundararajan's $H(\ln(x/H) - \gamma - \ln 2\pi)$. On the zero side, Bui–Keating–Smith ([arXiv:1506.03741](https://arxiv.org/abs/1506.03741), Theorem C1; GRH and a pair-correlation hypothesis for the $L$-function) give for $\sum_{x < n \le x+h}\Lambda(n)\chi(n)$ with $\chi$ primitive of conductor $f$ the variance $h\big(\ln(X/h) + \ln f - \gamma - \ln 2\pi\big)$; writing $\psi(x; q, a) = \varphi(q)^{-1}\sum_\chi\bar\chi(a)\psi(x,\chi)$ and taking the increments of different $\psi(x,\chi)$ uncorrelated (zeros of different $L$-functions independent), the variance is $\varphi(q)^{-2}\sum_\chi h(\ln(X/h) + \ln\mathrm{cond}\chi - \gamma - \ln 2\pi) = \frac{h}{\varphi(q)}\big[\ln(X/h) - \gamma - \ln 2\pi + \langle\ln\mathrm{cond}\rangle\big]$: the same bracket. The sieve side knows nothing of conductors; it produces $\langle\ln\mathrm{cond}\rangle$ as the constant of the shadow of the origin on the multiples of $q$.

## Round 191: the primes ([round191.txt](../../../data/study/preregister/round191.txt), [r191.py](../r191.py), [r191_check.py](../r191_check.py), [r191.json](../../../data/study/r191.json))

Registered before the data: at $10^{12}$ with $H = 1000$, for $q = 3, 5, 7$ the class-mean of $\mathrm{Var}/(A)$ within 3 SE of 1 and the class-mean of $\mathrm{Var}/(A_0)$ ($A_0$ = $A$ without the conductor term) more than 3 SE above 1 (R1); the same for $q = 4$ (R3); $10^9$ and $H = 3000$ reported. Windows $[10^9, 1.1\cdot10^9)$ and the fresh $[1.02\cdot10^{12}, 1.021\cdot10^{12})$, disjoint blocks, SE of a sample variance from the fourth moment. All pass:

| window | $H$ | $q$ | $\mathrm{Var}/A$ per class | mean ($z$) | $\mathrm{Var}/A_0$ mean ($z$) |
|---|---|---|---|---|---|
| $10^{12}$ | 1000 | 3 | 1.0021, 1.0022 | 1.0021 ($+2.1$) | 1.0306 ($+31$) |
| $10^{12}$ | 1000 | 4 | 1.0001, 1.0007 | 1.0004 ($+0.4$) | 1.0363 ($+36$) |
| $10^{12}$ | 1000 | 5 | 0.9996, 0.9983, 1.0009, 1.0032 | 1.0005 ($+0.7$) | 1.0630 ($+89$) |
| $10^{12}$ | 1000 | 7 | 1.0021, 1.0001, 0.9988, 1.0004, 1.0017, 1.0019 | 1.0008 ($+1.4$) | 1.0848 ($+147$) |
| $10^{12}$ | 3000 | 3, 4, 5, 7 | | 1.0027 ($+1.5$), 1.0005 ($+0.3$), 1.0007 ($+0.6$), 1.0017 ($+1.7$) | 1.033 ($+19$), 1.039 ($+22$), 1.067 ($+55$), 1.091 ($+91$) |
| $10^9$ | 1000 | 3, 4, 5, 7 | | 0.9997 ($-0.1$), 1.0027 ($+0.9$), 1.0017 ($+0.8$), 1.0013 ($+0.7$) | 1.044 ($+14$), 1.059 ($+19$), 1.099 ($+44$), 1.132 ($+73$) |
| $10^9$ | 3000 | 3, 4, 5, 7 | | 0.9954 ($-0.9$), 0.9991 ($-0.2$), 1.0017 ($+0.4$), 0.9995 ($-0.2$) | 1.044 ($+8$), 1.060 ($+11$), 1.108 ($+28$), 1.142 ($+45$) |

The sixteen class-means of $\mathrm{Var}/A$ lie between $0.995$ and $1.003$ with $|z| \le 2.1$; the conductor term, $2.7$–$8.4\,\%$ of the variance, is seen at $8$ to $147$ standard errors. The mod-3 readings at $10^{12}$ sit $+0.2\,\%$ high in both classes and both block lengths ($z = 2.1, 1.5$); a $1/\lambda$-sized correction of the pair law at $\lambda = 27.6$ is of that order and is not derived here.

## Round 192: the whole covariance matrix, character by character ([round192.txt](../../../data/study/preregister/round192.txt), [r192.py](../r192.py), [r192_check.py](../r192_check.py), [r192_matrix.py](../r192_matrix.py), [r192.json](../../../data/study/r192.json))

**The two-point class matrix of the sieve.** For units $a, b$ mod $q$ let $N(d)$ be the number of classes $p$ mod $q$ with $p$ and $p+d$ both units ($N(d) = \prod_{p^k \| q}p^{k-1}(p - 1 - [p \nmid d])$), the share of the pairs at distance $d$ that are $(a, a+d)$ being $1/N(d)$, and

$$\Phi_{ab}(\lambda) = \sum_{d > 0,\ d \equiv b - a\ (q)}\frac{S(d)}{N(d)}e^{-d/\lambda}.$$

For $a = b$, $\Phi_{aa} = Z_0(q;\lambda)/\varphi(q)$ (the identity above). For $a \ne b$ the class $b - a \not\equiv 0$ has no logarithm (round 189) and a constant; computed on the exact law ([r192_matrix.py](../r192_matrix.py), $\lambda = 3\cdot10^4$): with $K(u) = \varphi(q)^{-1}\sum_{\chi \bmod q}\chi(u)\ln\mathrm{cond}(\chi)$,

$$\Phi_{ab} + \Phi_{ba} = \frac{2\lambda}{\varphi(q)^2} - [a = b]\,\frac{\ln(2\pi\lambda)}{\varphi(q)} + \frac{K(b/a)}{\varphi(q)} + o(1)$$

holds for every ordered pair of units for $q = 3, 5, 7, 9, 15, 21$ to $2\cdot10^{-4}$ (for prime $q$ the off-diagonal constant is $-\frac{q-2}{(q-1)^2}\ln q$: $-0.27465, -0.10059, -0.05405$ for $q = 3, 5, 7$, computed $-0.27468, -0.10052$ to $-0.10069$, $-0.05404$ to $-0.05409$; for $q = 9$ two values, $-0.0916$ when $3 \mid b - a$ and $-0.0305$ otherwise; for $q = 15$ three, $-0.0687$, $-0.0503$, $0.0000$ by whether $3$, $5$ or neither divides $b - a$; the character sum gives exactly these). In words: the constant part of the sieve's two-point class matrix is $\varphi(q)^{-2}\sum_\chi\bar\chi(a)\chi(b)\ln\mathrm{cond}(\chi)$, the Fourier transform of $\ln\mathrm{cond}$ over the character group. (For prime $q$ this follows from round 191 and the row sums: the total over $b$ of the constants is the $q = 1$ constant, so the $q - 2$ equal off-diagonal entries are $-\frac{q-2}{q-1}\ln q/(q-2)/(q-1)$ each; for composite $q$ the same bookkeeping per divisor should give the identity, not written out: status computed.)

**Consequence.** Through the pair conjecture, with $B = \ln(x/H) + 1 - \gamma - \ln 2\pi$,

$$\mathrm{Cov}(N_a, N_b) = \frac{H}{\varphi(q)^2\lambda^2}\sum_{\chi \bmod q}\bar\chi(a)\chi(b)\,\big[B + \ln\mathrm{cond}(\chi)\big],$$

so the covariance matrix of the class counts is diagonal in the character basis: for $X_\chi = \sum_a\bar\chi(a)N_a$,

$$\mathbb E|X_\chi|^2 = \frac{H}{\lambda^2}\big(B + \ln\mathrm{cond}(\chi)\big), \qquad \mathbb E\,X_\chi\overline{X_\psi} = 0\ (\chi \ne \psi).$$

Each character fluctuates as the zeros of its own $L(s,\chi)$ prescribe, with its own conductor (Bui–Keating–Smith's single-$L$-function variance, count convention), and the sieve produces this conductor-by-conductor table from $S(d)$ alone.

**The primes.** Registered: at $10^{12}$ (fresh window $[1.03\cdot10^{12}, 1.031\cdot10^{12})$, $H = 1000$, $10^6$ blocks) every character mod 9 and mod 15 has $\mathbb E|X_\chi|^2$ within 3 SE of the prediction (R1), and the conductor-3 characters mod 9 and mod 15 are more than 3 SE below both alternatives $B + \ln q$ and $B + \langle\ln\mathrm{cond}\rangle_q$ (R2); cross-correlations reported (R3). All pass:

| $q$ | conductor | ratio to $(H/\lambda^2)(B + \ln\mathrm{cond})$ ($z$) | $z$ against $B + \ln q$ | $z$ against $B + \langle\ln\mathrm{cond}\rangle$ |
|---|---|---|---|---|
| 7 | 1 | 0.9997 ($-0.2$) | $-71$ | $-60$ |
| 7 | 7 (five characters) | 0.9988–1.0002 ($-1.2$ to $+0.2$) | same | $+11$ to $+15$ |
| 9 | 1 | 0.9997 ($-0.2$) | $-81$ | $-60$ |
| 9 | 3 | 1.0007 ($+0.5$) | $-38$ | $-19$ |
| 9 | 9 (four) | 0.9995–0.9999 ($-0.5$ to $-0.1$) | same | $+25$ |
| 15 | 1 | 0.9997 ($-0.2$) | $-99$ | $-64$ |
| 15 | 3 | 1.0007 ($+0.5$) | $-55$ | $-22$ |
| 15 | 5 (three) | 1.0011–1.0013 ($+0.8$ to $+1.3$) | $-36$ to $-51$ | $-4$ to $-6$ |
| 15 | 15 (three) | 0.9963–1.0001 ($-2.7$ to $+0.1$) | same | $+28$ to $+43$ |

Cross-correlations over 3 SE: 0 of 58 pairs (H = 1000 and 3000 together, 0 of 116). At $H = 3000$ ($3.3\cdot10^5$ blocks) the twenty ratios lie between 0.998 and 1.004, $|z| \le 2.1$. The principal character's row is Montgomery–Soundararajan's variance of the total count (ratio 0.9997 and 0.9990), read here on the primes at $10^{12}$ as well.

## What it says

The primes in a residue class fluctuate, interval by interval, exactly as much as the Hardy–Littlewood pair law says, and that law contains, on the multiples of the modulus, a constant that the sieve expresses as $\tfrac12\langle\ln\mathrm{cond}\chi\rangle$: the number the zeros of the Dirichlet $L$-functions carry as their density. For $q = 1$ this coincidence of the sieve and the zeros is Montgomery–Soundararajan against Goldston–Montgomery; here it is extended to every modulus with the conductor term, derived on the sieve side in closed form, and read on the primes at $10^9$ and $10^{12}$. Round 192 completes the matrix: the covariance of any two classes is the Fourier transform of $\ln\mathrm{cond}$, and in the character basis every $X_\chi$ has the variance of its own $L$-function; the primes at $10^{12}$ agree character by character, conductor by conductor (the conductor-3 characters mod 9 and mod 15 separate from the modulus and from the modulus' mean by 19 to 55 standard errors). Not done: the error term (the $+0.2\,\%$ at $q = 3$, $10^{12}$ in round 191; in round 192 nothing beyond $2.7\sigma$ in 40 readings), the moduli with $8 \mid q$, a written proof of the off-diagonal identity for composite $q$ (computed to $2\cdot10^{-4}$), and the third moment (the odd moments of Montgomery–Soundararajan, where the sieve and the zeros are known to differ in form).
