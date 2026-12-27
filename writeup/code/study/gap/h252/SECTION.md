## 296. Idea 29 (the bits of $D(Y)$): the tower is exact and its sparsity is **in the wrong place** — bit $k-1$ needs the *dense* low sets to precision $2^{k-j}$, and rung 2 already costs this log's $x^{1/2}$ (h252, registered $12{:}24$ UTC, verdict hashed before the held-out $10^8$ run; [`../gap/h252/NOTE.md`](../gap/h252/NOTE.md), `ident.py`, `p2fix.py`, `bits.py`, four json)

**The tower (exact; 0 failures).** With $B_j(Y)=\#\{n\le Y:\text{bit }j\text{ of }d(n)=1\}$,
$$D(Y)=\sum_{j\ge0}2^jB_j(Y),$$
verified at $Y=10^3,10^4,10^5,10^6,2\cdot10^6$ and at $10^7,10^8$. Independent cross-check of the whole pipeline: the segmented sieve gives $D(10^8)=1\,857\,511\,568$, and the hyperbola identity $2\sum_{x\le10^4}\lfloor10^8/x\rfloor-10^8$ gives the same integer.

**The two quoted facts, verified — and one correction, which is to my own reading, not to section 136.** $D(Y)\equiv\lfloor\sqrt Y\rfloor \pmod 2$: 0 failures for every $Y\le2\cdot10^6$. Section 136's mod-4 characterisation, $d_{\rm half}(n)=\#\{a\le\sqrt n:a\mid n\}$ odd $\iff$ $n=q^{4k+1}m^2$ with $q$ prime, $q\nmid m$, or $n$ a square with $d(n)\equiv1\pmod4$: **0 failures for every $n\le2\cdot10^6$**. My first implementation used $d\equiv3\pmod4$ in the square clause and failed on exactly $1414=\lfloor\sqrt{2\cdot10^6}\rfloor$ points — every square and nothing else, which is what identified the slip. Section 136 is exactly right; the residue 3 belongs to the *neighbouring* statement, $A_1=\{d\equiv2\ (4)\}\sqcup\{\text{squares with }d\equiv3\ (4)\}$.

**The demand law (derived before measuring; 0 failures for $k\le6$).**
$$D(Y)\bmod 2^k=\sum_{j<k}2^j\bigl(B_j(Y)\bmod 2^{k-j}\bigr).$$
Bit $k-1$ of $D$ therefore needs $B_0$ mod $2^k$, $B_1$ mod $2^{k-1}$, …, $B_{k-1}$ mod $2$. The **dense** low-$j$ counts must be known to high precision and the **sparse** high-$j$ ones only mod 2. Sparsity is real, and it sits on the terms that do not need it. This is why idea 29's conclusion — "the exact count is the sum of the bits and the ladder's cost is the maximum, not the sum" — is unavailable: the maximum is taken over the dense terms carrying the strictest precision demands. For *exact* $D$ ($31$ bits at $10^8$), $B_1$ is needed mod $2^{30}$, i.e. exactly.

**The premise is false — the idea's own decider, measured.** Densities $|A_j(Y)|/Y$:

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| $Y=10^7$ | 0.000316 | 0.12177 | 0.34864 | **0.41921** | 0.28736 | 0.12432 | 0.03292 | 0.00439 |
| $Y=10^8$ (held out) | 0.000100 | 0.10358 | 0.31682 | **0.41051** | 0.30592 | 0.14699 | 0.04595 | 0.00852 |

The sets are not "sparser as $k$ grows": the density **rises** to a peak at $j=3$ at both scales and only then falls. The genuinely sparse rungs are $j=0$ (the squares, free: $B_0=\lfloor\sqrt Y\rfloor$, exactly the measured $3.162\cdot10^{-4}$ and $10^{-4}$) and $j\ge7$ (negligible mass). Everything carrying mass is dense.

**Structure (proved, and confirmed exactly).** Since $d=2^vu$ with $u$ odd has $\mathrm{bit}_j(d)=\mathrm{bit}_{j-v}(u)$ for $j\ge v$ and $0$ below,
$$A_j=\bigsqcup_{v\le j}\{\,v_2(d(n))=v\ \text{and}\ \mathrm{bit}_{j-v}(u(n))=1\,\},$$
and the $v=j$ term is **all** of $\{v_2(d)=j\}$ — confirmed, $|A_j|\ge|\{v_2(d)=j\}|$ for every $j$ at both scales. Further, $\{v_2(d(n))=v\}=\{$square $\times$ $r$ prime powers with odd exponents, $\sum_i v_2(e_i+1)=v\}$: $v=0$ the squares, $v=1$ the $q^{4k+1}m^2$, $v=2$ either two such primes or one with $e\equiv3\pmod 8$. The decomposition $A_1=\{v_2(d)=1\}\sqcup\{\text{squares},d\equiv3\ (4)\}$ checks numerically: $1\,217\,713-1\,216\,121=1592$ against $3162$ squares ($1581$ = half), and $10\,357\,938-10\,352\,891=5047$ against $10\,000$ ($5000$). So the **shapes** idea 29 expects are exactly right; only the densities are not.

**Where the tower stalls, priced from this log.** Rung 1 ($D\bmod4$) needs $B_1\bmod2$: the *parity* of the prime-times-square count, which is section 136's object and costs $Y^{1/3}$ by the hull. Rung 2 ($D\bmod 8$) needs $B_1\bmod4$ — two bits of the same count. Section 102 of this log records $\pi\bmod2$ at $x^{5/12}$ and $\pi\bmod4$ at about $x^{1/2}$ (exact $\pi$ at $x^{2/3}$ combinatorial, $x^{1/2+\varepsilon}$ analytic). **Inference, labelled as such:** rung 2 is priced near $Y^{1/2}$ against the $Y^{1/3}$ already in hand, so $c_k$ is non-decreasing and the tower loses at $k=3$, one rung after the one we already have.

**What this section does not claim.** The exact reduction $\#\{n\le Y:d(n)\equiv2\ (4)\}=\sum_{k\ge0}\sum_m\#\{q:q^{4k+1}m^2\le Y,\ q\nmid m\}$ holds with 0 failures at $Y=10^4,10^5,10^6,2\cdot10^6$ (values $2403$, $18442$, $147\,058$, $276\,863$), and its $k=m=1$ term is $\pi(Y)$ — but it gives **no hardness barrier**: recovering $\pi(Y)$ needs the $m\ge2$ terms, i.e. $\sum_{m\le\sqrt Y}T(Y/m^2)$, which for $T=Y^{1/3}$ is already $3Y^{1/2}$. A fast $B_1$ does not yield a fast $\pi$, so "the bits are $\pi$-hard" would be false. The barrier is the demand law alone. Same shape as section 293's toothlessness finding, and recorded here so the argument is not leaned on later.

**Clauses.** P1, P2 (after the fix), P3, P5, P6 and the demand law held. **P4 failed 3 of 7**: $j=1$ ($0.1218$ vs registered $[0.085,0.105]$) because I derived that interval at $10^8$ and registered it for $10^7$; $j=2$ ($0.3486$ vs $[0.35,0.52]$) and $j=5$ ($0.1243$ vs $[0.02,0.12]$), both marginal. **P7(a) failed** ($0.10358$ vs $[0.085,0.100]$): I truncated the $m$-sum near $m=5$ when deriving the bound, and the tail to $m\approx10^4$ adds about $0.006$. P7(b,c,d) held — density falls $10^7\to10^8$ with ratio $1.176$ against the $\log$-ratio $8/7=1.143$, the ordering $A_2>A_1$ persists, and the tower identity holds. **P5, the clause that carries the verdict, is the idea's own premise and it failed as predicted.**

**Owed.** No cost exponent is measured anywhere here — no algorithm is exhibited for any $B_j$, so every statement about $c_k$ is an inference from the structure plus section 102's recorded exponents, as pre-registered. The $x^{1/2}$ for $\pi\bmod4$ is this log's own figure and was not re-derived.
