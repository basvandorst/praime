# The Lambert series of the singular series and the constants of the class sums (round 194, 22 Dec 2026)

Registration: [round194.txt](../../../data/study/preregister/round194.txt). Code: [r194.py](../r194.py), results [r194.json](../r194.json).

Status: see the section *Results* at the end. The derivation below is written before the run; the labels proved / computed are per step.

## 1. The Lambert series (proved)

Let $S(n)$ be the Hardy–Littlewood singular series with mean $1$ over all integers: $S(n) = 0$ for odd $n$ and $S(n) = 2C_2 \prod_{p \mid n,\, p > 2} \frac{p-1}{p-2}$ for even $n$, $2C_2 = \prod_{p>2}\bigl(1 - \frac{1}{(p-1)^2}\bigr) = 1.3203\ldots$.

Define on even squarefree $e$

$$w(e) = \prod_{p \mid e,\ p > 2} \frac{1}{p(p-2)}, \qquad g(e) = \tfrac12\, e\,w(e) = \prod_{p \mid e,\ p>2}\frac{1}{p-2},$$

and $g(e) = 0$ for every other $e$ ($g(2) = 1$). Then

$$S(n) = 2C_2 \sum_{e \mid n} g(e)$$

for every $n \ge 1$: both sides vanish for odd $n$, and for even $n$ the divisor sum over even squarefree $e \mid n$ is $\prod_{p \mid n,\,p>2}\bigl(1 + \frac{1}{p-2}\bigr) = \prod \frac{p-1}{p-2}$. Hence, for $|z| < 1$,

$$F(z) := \sum_{n \ge 1} S(n) z^n = 2C_2 \sum_{e} g(e) \frac{z^e}{1 - z^e}. \tag{L}$$

Here $C_2 = \prod_{p>2}\bigl(1 - \frac{1}{(p-1)^2}\bigr) = 0.66016\ldots$ (the twin-prime constant), so $S(2) = 2C_2 = 1.3203$. Check at $z \to 1$: $\frac{z^e}{1-z^e} \approx \frac{\lambda}{e}$ for $z = e^{-1/\lambda}$, and $2C_2 \sum_e g(e)/e = C_2 \sum_e w(e) = C_2 \prod_{p>2}\bigl(1 + \frac{1}{p(p-2)}\bigr) = C_2 \prod_{p>2} \frac{(p-1)^2}{p(p-2)} = 1$, so $F(e^{-1/\lambda}) = \lambda + O(\ln \lambda)$, as it must (mean $1$ over all $n$, mean $2$ over even $n$).

The weights $g(e)$ have a log-density: the primes $p > 2$ divide $e$ independently with probability $\frac{1/(p-2)}{1 + 1/(p-2)} = \frac{1}{p-1}$, and $2 \mid e$ always. We write

$$A(X) = 2C_2 \sum_{e \le X} g(e) = \ln X + C_A + o(1),$$

the Mertens-type asymptotic (the coefficient of $\ln X$ is $2C_2 \cdot \lim \frac{1}{\ln X}\sum_{e\le X} g(e) = 1$ by the same Euler product; the constant $C_A$ is not needed below, it cancels in every difference we take). Restricted to $e$ with $\gcd(e, d) = h$ for a fixed $d$, the log-density is $P(h) = \prod_{p \mid h, p>2}\frac{1}{p-1}\prod_{p \mid d,\, p \nmid h,\, p > 2}\frac{p-2}{p-1}$ (and $0$ unless $2 \mid h$ when $2 \mid d$); restricted to $e$ in a fixed unit class mod $q$ it is $\frac{1}{\varphi(q)}\prod_{p\mid q,\,p>2}\frac{p-2}{p-1}$ (equidistribution of primes in progressions, Dirichlet).

## 2. The zero class for every $q$ (proved relative to the Mertens asymptotic)

With $u = e^{-1/\lambda}$, $\zeta_q = e^{2\pi i/q}$ and Ramanujan's sum $c_o(m) = \sum_{d \mid \gcd(o,m)} d\,\mu(o/d)$,

$$Z_0(q;\lambda) := \sum_{n \equiv 0\ (q)} S(n) u^n = \frac{1}{q}\sum_{j \bmod q} F(\zeta_q^j u) = \frac{2C_2}{q} \sum_{o \mid q} \sum_e g(e) \sum_{m \ge 1} u^{em} c_o(em),$$

grouping $j$ by the order $o$ of $\zeta_q^j$. For fixed $e$ and $d \mid o$ the inner sum $\sum_{m:\ d \mid em} u^{em} = \frac{u^{e d'}}{1 - u^{e d'}}$ with $d' = d/\gcd(d,e)$. So

$$Z_0(q;\lambda) = \frac{2C_2}{q}\sum_{o \mid q}\sum_{d \mid o} d\,\mu(o/d) \sum_e g(e)\, \frac{u^{e d'}}{1 - u^{e d'}}. \tag{Z}$$

*Main term.* Write $\frac{u^{t}}{1-u^{t}} = \frac{\lambda}{t} + H(t/\lambda)$ with $H(s) = \frac{1}{e^s - 1} - \frac1s$, $H(0^+) = -\tfrac12$, $H(\infty) = 0$. The $\lambda$-part of (Z) is $\frac{\lambda}{q}\sum_{o\mid q}\sum_{d \mid o} d\,\mu(o/d)\, 2C_2\sum_e g(e)\frac{\gcd(d,e)}{e\,d}$. For squarefree $o$, $\sum_{d \mid o}\mu(o/d)\gcd(d,e) = \prod_{p \mid o}(\gcd(p,e) - 1)$ vanishes unless $o \mid e$, where it is $\varphi(o)$; for non-squarefree $o$ the same product formula (over $p^k \,\|\, o$, with $e$ squarefree) gives $0$. With $2C_2\sum_{e:\ o \mid e} g(e)/e = C_2\sum_{e:\ o\mid e} w(e) = \prod_{p \mid o,\ p>2}\frac{1}{(p-1)^2}$ (section 1: $w$ is multiplicative, $C_2\sum_e w(e) = 1$, and fixing $o \mid e$ costs the factor $w(o)\prod_{p\mid o,p>2}(1 + \frac{1}{p(p-2)})^{-1}$) the $\lambda$-part is

$$\frac{\lambda}{q}\sum_{o \mid q,\ o\ \text{squarefree}} \frac{\varphi(o)}{\prod_{p\mid o, p>2}(p-1)^2} = \frac{\lambda}{q}\sum_{o \mid q} \frac{\mu(o)^2}{\varphi(o)} = \frac{\lambda}{q}\prod_{p \mid q}\frac{p}{p-1} = \frac{\lambda}{\varphi(q)}.$$

*Constant term.* The remaining part of (Z) is $\frac{2C_2}{q}\sum_o \sum_{d\mid o} d\,\mu(o/d)\sum_e g(e) H(e d'/\lambda)$. Compare with the $q = 1$ sum $Z(\lambda) - \lambda = 2C_2\sum_e g(e) H(e/\lambda)$, using $\sum_{o \mid q}\sum_{d \mid o} d\,\mu(o/d) = \sum_{o \mid q}\varphi(o) = q$:

$$Z_0(q;\lambda) - \frac{\lambda}{\varphi(q)} - \bigl(Z(\lambda) - \lambda\bigr) = \frac{2C_2}{q}\sum_{o\mid q}\sum_{d \mid o} d\,\mu(o/d) \sum_e g(e)\bigl[H(e d'/\lambda) - H(e/\lambda)\bigr].$$

Split the $e$-sum by $h = \gcd(d,e)$, so $d' = d/h$ is fixed on each part. On the part with log-density $P(h)$ (section 1), partial summation against $A_h(X) = P(h)\ln X + C_h + o(1)$ gives, for a smooth $G$ with $G(0^+)$, $G(\infty)$ finite and $G'$ integrable,

$$\sum_{e:\ \gcd(d,e) = h} 2C_2 g(e)\, G(e/\lambda) = P(h)\Bigl[\bigl(G(0^+) - G(\infty)\bigr)\ln\lambda + \int_0^\infty \ln s\,(-G'(s))\,ds\Bigr] + C_h\bigl(G(0^+) - G(\infty)\bigr) + o(1).$$

Apply this to $G(s) = H(s\,d/h) - H(s)$: $G(0^+) = G(\infty) = 0$, so the $\ln \lambda$ and $C_h$ terms drop, and substituting $s' = s d/h$ in the first integral,

$$\int_0^\infty \ln s\,(-G'(s))\,ds = \ln\frac{h}{d}\,\bigl(H(0^+) - H(\infty)\bigr) = \tfrac12 \ln\frac{d}{h}.$$

Hence

$$Z_0(q;\lambda) - \frac{\lambda}{\varphi(q)} = Z(\lambda) - \lambda + \frac{1}{2q}\sum_{o \mid q}\sum_{d \mid o} d\,\mu(o/d)\ \mathbb E_e\Bigl[\ln\frac{d}{\gcd(d,e)}\Bigr] + o(1),$$

where $\mathbb E_e$ is the expectation under the log-density of section 1: $\mathbb E_e[\ln \gcd(d,e)] = [2 \mid d]\ln 2 + \sum_{p \mid d,\ p>2}\frac{\ln p}{p-1}$. Put

$$\gamma(d) := \ln d - [2 \mid d]\ln 2 - \sum_{p \mid d,\ p > 2}\frac{\ln p}{p-1}.$$

Finally $\sum_{o \mid q}\sum_{d \mid o} d\,\mu(o/d)\gamma(d) = \sum_{d \mid q} d\,\gamma(d)\sum_{o:\ d \mid o \mid q}\mu(o/d) = q\,\gamma(q)$, since $\sum_{o: d \mid o \mid q}\mu(o/d) = [d = q]$. With $Z(\lambda) = \lambda - \tfrac12\ln(2\pi\lambda) + o(1)$ (Montgomery–Soundararajan, round 190):

$$\boxed{\;Z_0(q;\lambda) = \frac{\lambda}{\varphi(q)} - \tfrac12 \ln(2\pi\lambda) + \tfrac12\,\gamma(q) + o(1),\qquad \gamma(q) = \ln q - [2\mid q]\ln 2 - \sum_{p \mid q,\ p>2}\frac{\ln p}{p-1}\;}$$

for every $q \ge 1$.

## 3. The mean log-conductor (proved)

$\gamma$ is additive over coprime factors, and $\gamma(p^k) = \ln p\,\bigl(k - \frac{1}{p-1}\bigr) = \ln p\,\bigl(\frac{p-2}{p-1} + k - 1\bigr)$ for $p > 2$, $\gamma(2) = 0$, $\gamma(2^k) = (k-1)\ln 2$ for $k \ge 2$. The mean of $\ln \mathrm{cond}\,\chi$ over the characters mod $q$ is additive over coprime factors too (the conductor of a product character is the product of the conductors), and the prime-power values were computed in round 191 ($\langle \ln\mathrm{cond}\rangle_{p^k} = \ln p[(p-2)/(p-1) + k - 1]$ for odd $p$; $\langle\ln\mathrm{cond}\rangle_4 = \ln 2$, and for $2^k$, $k\ge 3$: $2^{1-k}[2\ln 2 + \sum_{j=3}^k 2^{j-2}\,j\ln 2] = (k-1)\ln 2$). Hence

$$\langle \ln \mathrm{cond}\,\chi\rangle_{\chi \bmod q} = \gamma(q) \qquad (q \ge 1),$$

and the boxed law of section 2 is the zero class = half the mean log-conductor, now for every modulus, with the explicit elementary formula for the mean. H1 of the registration checks this identity numerically for $q \le 300$.

## 4. Coprime classes of a prime modulus (proved relative to the same inputs)

Let $q$ be an odd prime and $\gcd(r,q) = 1$. From (L), $\sum_{n \equiv r\ (q)} S(n)u^n = 2C_2\sum_e g(e)\sum_{m:\ em \equiv r\ (q)} u^{em}$; the inner sum is empty unless $q \nmid e$, and then $m \equiv r e^{-1} =: n_0(e) \in \{1,\dots,q-1\}$ mod $q$, so it equals $\frac{u^{e n_0}}{1 - u^{eq}} = \frac{\lambda}{eq} + H_{n_0}(e/\lambda)$ with

$$H_n(s) = \frac{e^{-sn}}{1 - e^{-sq}} - \frac{1}{sq}, \qquad H_n(0^+) = \tfrac12 - \frac nq,\quad H_n(\infty) = 0.$$

*Main term.* $\frac{\lambda}{q}\,2C_2\sum_{q \nmid e} w(e) = \frac{\lambda}{q}\cdot\frac{q(q-2)}{(q-1)^2} = \lambda\,\frac{q-2}{(q-1)^2}$: the Hardy–Littlewood mass of a coprime class (the zero class has $\frac{1}{q-1}$, the $q-1$ coprime classes share the rest).

*Even part.* The $e$ with $q \nmid e$ have total log-density $\frac{q-2}{q-1}$ and $n_0(e)$ is equidistributed over the units (Dirichlet). The mean over units of $H_n$ is $\frac{1}{q-1}\sum_{n=1}^{q-1}H_n(s) = \frac{1}{q-1}\bigl[H(s) - H(qs)\bigr]$, because $\sum_{n=1}^{q-1}\frac{e^{-sn}}{1-e^{-sq}} = \sum_{m\ge1,\ q\nmid m}e^{-sm} = \frac{1}{e^s-1} - \frac{1}{e^{qs}-1}$. Partial summation as in section 2 ($G = H(s) - H(qs)$ has $G(0^+) = G(\infty) = 0$) gives the Frullani value $\frac{q-2}{q-1}\cdot\frac{1}{q-1}\cdot\tfrac12\ln\frac1q\cdot(-1)\cdot\ldots$; carefully: $\int_0^\infty \ln s\,(-G'(s))\,ds = \ln\frac{1}{q}\,(H(0^+) - H(\infty)) = \tfrac12 \ln q$ with the sign from $s' = qs$, so the even part of the constant is

$$E(q) = -\tfrac12\,\ln q\;\frac{q-2}{(q-1)^2}.$$

(Sign check: the $q - 1$ coprime classes together with the zero class must sum to $Z(\lambda)$; the zero class carries $+\tfrac12\gamma(q) = \tfrac12\ln q\,\frac{q-2}{q-1}$ beyond $-\tfrac12\ln(2\pi\lambda)$, so the coprime classes must carry $-\tfrac12\ln q\,\frac{q-2}{q-1}$ in total, i.e. $E(q)$ each.)

*Odd part.* The deviation of $H_{n_0(e)}$ from its unit-mean is, at $s = 0^+$, $f(n_0) = \tfrac12 - \frac{n_0}{q}$ (mean $0$ over units, odd under $n \to q-n$); the $s^1$ coefficient $\frac{n^2 - nq + q^2/6}{2q}$ is even under $n \to q - n$ and has mean $-\frac{1}{12}$, which is part of the Frullani integral above; the $s^2$ coefficient is odd again, and so on. Expanding $f$ in the odd characters, $f(n) = \sum_{\chi(-1) = -1} a_\chi\chi(n)$, $a_\chi = \frac{1}{q-1}\sum_{n=1}^{q-1}\bar\chi(n)\bigl(\tfrac12 - \tfrac nq\bigr)$, and using $\chi(n_0(e)) = \chi(r)\bar\chi(e)$,

$$O_r(q) = 2C_2\sum_{\chi\ \text{odd}} a_\chi\,\chi(r)\,\sum_e g(e)\bar\chi(e) = 2C_2\sum_{\chi\ \text{odd}} a_\chi\,\chi(r)\,\bar\chi(2)\prod_{p \nmid 2q}\Bigl(1 + \frac{\bar\chi(p)}{p-2}\Bigr),$$

the $e$-sum being $\sum_{m\ \text{odd squarefree},\ q \nmid m} \bar\chi(2m)\prod_{p\mid m}\frac{1}{p-2}$. The product converges (conditionally; it equals $L(1,\bar\chi)\,(1 - \bar\chi(2)/2)\prod_{p>2}(1 + \frac{\bar\chi(p)}{p-2})(1 - \frac{\bar\chi(p)}{p})$ with the last product absolutely convergent), and the cutoff $u^{\cdots}$ is removed by Abel's theorem: the odd parts of the higher Taylor coefficients of $H_n$ contribute $\lambda^{-k}\sum_{e \lesssim \lambda} g(e)\bar\chi(e)e^k = o(1)$ because the partial sums of $g(e)\bar\chi(e)$ converge. So

$$\boxed{\;\sum_{n \equiv r\ (q)} S(n)e^{-n/\lambda} = \lambda\,\frac{q-2}{(q-1)^2} - \tfrac12\ln q\,\frac{q-2}{(q-1)^2} + O_r(q) + o(1),\qquad O_{q-r}(q) = -O_r(q).\;}$$

The odd part is new: it is a bias between the gap classes $r$ and $q - r$ of size governed by $L(1,\chi)$ for the odd characters, which the character-basis covariance matrix of round 192 (an even function of the class ratio) cannot contain.

## Results (22 Dec 2026; [r194.py](../r194.py), log in r194.json; independent check [r194_check.py](../r194_check.py))

**H1 passed (exact).** $\max_{q \le 300}\lvert\langle\ln\mathrm{cond}\rangle_q - \gamma(q)\rvert = 9\cdot10^{-16}$ (primitive-character counts); the check script builds all $\varphi(q)$ characters mod $q \le 60$ explicitly (CRT, conductor by the kernel test) and finds $4\cdot10^{-16}$.

**H2 passed.** Zero-class constant $c_0(q) = Z_0 - \lambda/\varphi(q) + \tfrac12\ln\lambda$ against $-\tfrac12\ln 2\pi + \tfrac12\gamma(q)$, sieve range $D = 3.2\cdot10^6$:

| $q$ | 8 | 16 | 24 | 32 | 40 | 48 | 12 | 18 | 20 | 36 | 60 | 72 | 15 | 45 | 9 | 27 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| prediction | −0.2258 | 0.1208 | 0.0489 | 0.4674 | 0.3778 | 0.3954 | −0.2977 | −0.0950 | 0.0312 | 0.2516 | 0.3058 | 0.5982 | −0.0408 | 0.5086 | −0.0950 | 0.4543 |
| diff at $\lambda = 3\cdot10^4$ ($10^{-4}$) | 1.7 | 3.2 | 2.5 | 5.9 | 3.6 | 4.6 | 1.3 | 1.9 | 2.0 | 3.6 | 2.6 | 6.6 | 1.8 | 3.7 | 1.9 | 5.1 |
| diff at $\lambda = 10^5$ ($10^{-4}$) | 0.6 | 1.1 | 0.8 | 2.0 | 1.4 | 1.5 | 0.5 | 0.7 | 0.8 | 1.2 | 1.3 | 2.3 | 0.6 | 1.7 | 0.7 | 1.7 |

Every difference shrinks by the factor $3$ between the two $\lambda$ (the $O(1/\lambda)$ tail, $\propto q$). The moduli with $8 \mid q$ and the composite moduli, open in round 191, obey the same law. The check script (S from `factorint`, $\lambda = 10^4$) agrees to $8\cdot10^{-4}$.

**H3 passed, control passed.** For $q = 3, 5, 7, 11, 13$ and all $42$ coprime classes, the constant of $\sum_{n\equiv r(q)}S(n)e^{-n/\lambda}$ minus $\lambda(q-2)/(q-1)^2$ equals $E(q) + O_r(q)$ within $2.3\cdot10^{-4}$ at $\lambda = 10^5$ (within $7.5\cdot10^{-4}$ at $3\cdot10^4$), while $\lvert O_r(q)\rvert$ ranges from $0.038$ to $0.884$: without the odd part the differences are $0.16$ ($q=3$), up to $0.61$ ($q = 5$), $0.65$ ($q=7$), $0.71$ ($q = 11$), $0.88$ ($q=13$). Examples ($\lambda = 10^5$):

| $q$, $r$ | 3, 1 | 3, 2 | 5, 1 | 5, 2 | 7, 1 | 7, 3 | 11, 5 | 13, 4 | 13, 7 |
|---|---|---|---|---|---|---|---|---|---|
| measured | −0.29383 | 0.01917 | 0.05691 | 0.46038 | −0.78808 | −0.41186 | −0.82249 | 0.78595 | −0.91018 |
| $E(q)$ | −0.13733 | −0.13733 | −0.15088 | −0.15088 | −0.13513 | −0.13513 | −0.10791 | −0.09797 | −0.09797 |
| $O_r(q)$ | −0.15652 | 0.15652 | 0.20785 | 0.61124 | −0.65299 | −0.27666 | −0.71466 | 0.88395 | −0.81200 |

The check script recomputes $O_r$ for $q = 3, 5, 7$ from the brute-force partial sums $\sum_{e \le 3\cdot10^6} g(e)\bar\chi(e)$ (no $L$-values) and agrees to $4\cdot10^{-4}$ at $\lambda = 10^4$. The even nonprincipal characters contribute nothing ($\tfrac12(c_r + c_{q-r}) = E(q)$ to $10^{-4}$ for $q = 5, 7, 11, 13$), as the argument predicts.

**What it says.** (i) The mean log-conductor of the characters mod $q$ has the elementary closed form $\gamma(q) = \ln q - [2 \mid q]\ln 2 - \sum_{p \mid q,\,p>2}\ln p/(p-1)$. (ii) The zero class = half the mean log-conductor law (FACTS 2066) holds for every modulus, by one proof. (iii) For a prime modulus the gap classes $r$ and $q - r$ are *not* symmetric in the Hardy–Littlewood law: their constants differ by $2O_r(q)$, a bias governed by $L(1,\chi)$ of the odd characters, of relative size $O_r/\lambda$ in the gap frequencies (for consecutive primes near $e^\lambda$: about $0.3/\lambda$ between gaps $\equiv 2$ and $\equiv 1 \pmod 3$, the class $2$ favoured). The symmetric two-point matrix of round 192 cannot see it; an ordered statistic can.

**Prior art and the primes (added after the run).** An antisymmetric $L(1,\chi)$-term of this kind is already in Lemke Oliver–Soundararajan's second-order constant $c_2(q;(a,b))$ for consecutive primes ([arXiv 1603.03720](https://arxiv.org/abs/1603.03720), their (2.23): a sum over odd characters of $L(0,\chi)L(1,\chi)A_{q,\chi}(\bar\chi(b) - \bar\chi(a))$, the symmetric part (1.2) being $\ln 2\pi - \varphi(q)\Lambda(q/(q,b-a))/\varphi(q/(q,b-a))$). So the *phenomenon* (transitions $a \to b$ and $b \to a$ are not equally frequent) is theirs; what is ours is the exact constant $O_r(q)$ of the unconditioned class sums, its proof from the Lambert series, and the formula $\gamma(q)$. On the primes (round 190, $36{,}179{,}974$ gaps at $1.01\cdot10^{12}$, [r190_1e12.json](../../../data/study/r190_1e12.json)):

| | $P(g\equiv1) - P(g\equiv2)$, $q=3$ | $P(g\equiv2) - P(g\equiv3)$, $q=5$ | $P(g\equiv1) - P(g\equiv4)$, $q=5$ |
|---|---|---|---|
| primes | $5.5\cdot10^{-8}$ | $0.03904$ | $0.01388$ |
| discrete law (this note, $2O_r/Z$) | $-0.01397$ | $0.04398$ | $0.01553$ |
| conditioned law (round 47, order 2) | $-7\cdot10^{-7}$ | $0.03901$ | $0.01395$ |

For $q = 3$ the primes are *exactly* symmetric, and must be: the residues of consecutive primes $> 3$ alternate between the classes $1$ and $2$ whenever the gap is not divisible by $3$, so the transitions $1 \to 2$ and $2 \to 1$ differ in number by at most one. The discrete law's odd part $2O_1(3)/\lambda = -0.31/\lambda$ is therefore entirely an artefact of ignoring that the primes in between must be absent, and the conditioning of round 47 removes it to $7\cdot10^{-7}$. For $q = 5$ no such constraint exists (a cycle $1\to2\to3\to4\to1$ has all gaps $\equiv 1$), the bias is real and large ($3.9\%$ between the gap classes $2$ and $3$ at $10^{12}$), the discrete law overshoots it by $13\%$ and the conditioned law has it to $3\cdot10^{-5}$ (one standard error is $7\cdot10^{-5}$). Open: a closed form of the *conditioned* odd part (it should be Lemke Oliver–Soundararajan's antisymmetric $c_2$; the match of the order-2 conditioned law with the primes to $3\cdot10^{-5}$ says the two conditionings agree), and the non-coprime classes of composite $q$.

**Lesson.** The multiplicative structure of $S$ gives a Lambert series; restricting to a residue class is then a statement about the orbit of $e \mapsto$ (class of $e^{-1}r$), and all constants are Frullani integrals plus Dirichlet-series values at $s = 1$. The whole of rounds 189–191 (rescaling identity, prime-power formula, conductor average) collapses to section 2.
