# Ten experiments (Dutch: Tien experimenten)

Page of 10 December 2026. Kind: report with ten interactive charts and tables; every prediction and pass mark was fixed before any code ran. Six passed, four failed, two of the four through an error in the page author's own prediction.

## Finite fields, where the Riemann hypothesis is a theorem

- E1, passed. Twin irreducible polynomials over $\mathbb{F}_2$: pairs $f$, $f + t^2 + t$ both irreducible of degree $n$. Prediction $S \cdot 2^n/n^2$ with $S = 3.3315$. Ratio measured/predicted at degrees 26-29: 1.0000, 1.0022, 0.9992, 1.0003 (2,127,296 twins at degree 29); seven shifts agree. A first run showed a constant 3.8 % excess at every shift: a rounding error in $S$, since $(1 - 2/Q)/(1 - 1/Q)^2$ loses all digits at $Q \approx 2^{53}$; with `log1p` it vanished.
- E2, passed. Same count over $\mathbb{F}_q$, $q = 3$ to $23$, degrees 4 and 5. Bary-Soroker's theorem bounds the deviation by $O(1/\sqrt q)$; from $q = 7$ the deviation times $\sqrt q$ is at most 0.24 (mark 2). The singular series improves the prediction in 14 of 16 cases. Over $\mathbb{F}_3$ degree 4 has no twin at all; even degrees start with a deficit that disappears around degree 12.
- E3, passed. Variance of $\sum \Lambda(f)$ over short intervals $\{f : \deg(f - A) \le h\}$ at $q = 2$, degree 24: Keating-Rudnick's $q^{h+1}(n - h - 2)$ holds to 0.93-1.00 for $h \le 14$, while the random (Cramer) model $q^{h+1} n$ sinks to 0.2. The function-field counterpart of Goldston-Montgomery.

## Class numbers

- E4, passed. For 61 polynomials $n^2 + n + A$ the number of primes for $n < 200{,}000$ is predicted from the class number alone via $L(1, \chi_d) = \pi h(d)/\sqrt{|d|}$, $d = 1 - 4A$. All 60 test polynomials within 3 %, most within 0.5 %; the standardised deviations have spread 0.64 instead of 1. $n^2 + n + 247757$ ($d = -991027$, $h = 63$) gives 74,412 primes, 24 % more than Euler's $n^2 + n + 41$ (59,809). There are 193 discriminants with $|d| \le 4 \cdot 10^6$ whose $L(1, \chi)$ is smaller than that of $-163$.
- E5, failed in part. The least split prime $n^+(d)$ over 1.2 million fundamental discriminants: the median rises from 2 to 31 as $L(1, \chi)$ falls (factor 10.3, mark 5); for $|d| > 10^5$, $n^+/\ln^2|d| < 0.49$ (mark 1). The prediction that the Heegner discriminants hold all records of $n^+/\ln^2|d|$ failed: $d = -232$ (class number 2) is fourth with 1.045, ahead of $-67$ and $-43$. For $-163$, $n^+ = 41$, which is why $n^2 + n + 41$ is prime for $n = 0$ to $39$.

## Integers and parity

- E6, passed. Beurling systems: every prime $p \le 10^7$ moved to $p e^{\delta u}$, $u$ uniform in $[-1, 1]$. With the true primes $N(x) = \lfloor x \rfloor$ with error $O(1)$ (rms 0.3-0.6); any shift makes the error noise of order $\sqrt{\delta x}$, exponent 0.46-0.53 for all $\delta$ and three seeds (mark 0.4-0.6). Reading: all Riemann-type regularity rests on the integers being exactly spaced.
- E7, passed. Liouville $\lambda(n)$ to $10^9$: $L(N) = \sum \lambda(n)$ first positive at $N = 906{,}150{,}257$ (Tanaka 1980, used as the sieve check). The Chowla sums $\sum \lambda(n)\lambda(n+1)$, $\sum \lambda(n)\lambda(n+2)$ and the triple sum stay below $1.94\sqrt N$ (mark $5\sqrt N$), no drift.

## Where the prediction failed

- E8. Semiprimes $pq$ with $p \equiv q \equiv 3 \pmod 4$ outnumber those with $p \equiv q \equiv 1$ (Dummit-Granville-Kisilevsky 2016; cause $\sum \chi_4(p)/p = -0.33498$). Measured difference over all $pq$: 0.1314 at $10^4$ down to 0.0696 at $10^9$ (38,286,399 against 28,930,103). The page's formula lacked a factor 2 in the denominator; with it the prediction is still 7-18 % low (mark 5 %).
- E9. Sathe-Selberg for numbers with $k$ distinct prime factors at $x = 10^8$: within 10 % only for $k = 1$; 15-21 % low for $k = 2$-$4$; factors 3 and 16 high for $k = 6, 7$. Still better than Landau for most $k$; $\ln \ln 10^8 = 2.9$ is too small for the asymptotic.
- E10, failed in part. Linnik: $P(q)$, the largest of the least primes in the residue classes mod a prime $q$. The coupon-collector model $\varphi(q) \ln q \ln \varphi(q)$ is right on average (0.978, mark $1 \pm 0.3$), but the bound $P(q) < \varphi(q) \ln^2 q$ fails: ratio 2.16 at $q = 461$, up to 1.81 above $q = 3000$, and the average rises slowly. The primes fill the classes faster than coupons would.

## Insights stated

$\mathbb{F}_2[t]$ as a test bench: Hardy-Littlewood and the variance law hold there at degrees 20-30 to a few thousandths, so open points of the integer study can be re-measured where proofs exist. A search for the smallest $L(1, \chi_d)$ to $|d| = 10^9$ may give a quadratic polynomial richer in primes than any on record. A product over all irreducibles must be summed as `log1p` terms, or a fake effect of a few percent appears that looks exactly like a discovery.

## Relation to the repo

`EXPERIMENTS.md`, `writeup/code/study/prereg/` (PREREG and RESULTS of these ten), `STUDY.md` (the 20 % residue-class variance remainder), `RIEMANN.md` section 23.
