## 344. Section 337's super-cancellation and section 342's owed factor $2.8$: **both dissolve — they are a median statistic read against a mean-scaled null, and the rotation's variance is heavy-tailed in $\beta$. Section 337's $\sum\rho \approx -0.39$ is invalid, and the first piece is the *worst* place in the band for cancellation, not the best** (h299, registered before any run, verdict hashed before the held-out $10^{12}$; [`../gap/h299/PREDICTION.txt`](../gap/h299/PREDICTION.txt), `exact.py`, `conv.py`, `tail.py`, `heldout.py`, `quad.py`, `ratio.py`, four json)

Section 337 found the first-piece leftover cancelling a factor $2.2$ better than $\sqrt{n/12}$ ($Q$ median $0.30$ against the half-normal median $0.674$, eight of nine $Q_-\le0.36$, null probability $1.5\cdot10^{-4}$) and inferred $1+2\sum\rho\approx0.23$, hence $\sum\rho\approx-0.39$. Section 342 then derived the exact autocovariance and reported that it still **over-predicts $\mathbb E B^2$ by $2.8$ when long runs are included**, calling the excess "a genuine discrepancy-theory effect that Proposition R does not reach". Neither is an effect.

### 1. The variance in closed form, and why $1+2\sum\rho$ is not available

With $\psi(t)=\{t\}-\tfrac12$ and $S_n(c)=\sum_{h<n}\psi(c+h\beta)$, Parseval on $\psi$'s Fourier series gives, for $V:=\operatorname{Var}(S_n)/\operatorname{Var}\psi$,

$$V(\beta,n)\;=\;\frac{6}{\pi^2}\sum_{m\ge1}\frac{1}{m^2}\,\frac{\sin^2(\pi mn\beta)}{\sin^2(\pi m\beta)}\;=\;n+12\sum_{d=1}^{n-1}(n-d)\,B_2(\{d\beta\}),$$

the two forms being **the same number** — the second is section 342's $r(d)=6B_2(\{d\beta\})$ assembled into a block variance. At $n=1$ both give $\tfrac{6}{\pi^2}\sum m^{-2}=1$. [`exact.py`](../gap/h299/exact.py) confirms the identity; the residual is pure truncation of the $m$-sum, falling exactly like $1/M$ — $5.13\cdot10^{-4},\,1.03\cdot10^{-4},\,2.05\cdot10^{-5},\,5.13\cdot10^{-6}$ at $M=2\cdot10^5,10^6,5\cdot10^6,2\cdot10^7$ ([`conv.py`](../gap/h299/conv.py)).

**The error both sections made is the same one, and it is visible in the left-hand form.** Writing $V\approx n\,(1+2\sum_d\rho_d)$ assumes $\sum_d r(d)$ converges to a constant. For a rotation it does not: $r(d)=6B_2(\{d\beta\})$ oscillates without decay, and $V$ is governed by how close $m\beta$ comes to integers, i.e. by the continued fraction of $\beta$. The classical Ostrowski bound makes $|S_n|=O\bigl(\sum_{q_i\le n}a_{i+1}\bigr)$, polylogarithmic for badly approximable $\beta$ — **sub-linear, not $\sqrt n$**. So "$\sum\rho\approx-0.39$" is not a measurement of a correlation sum; it is a linear model fitted to a quantity that is not linear.

### 2. The mean is linear, the median is not: $V$ is heavy-tailed in $\beta$

On the real band $\beta_x=Y/x^2$, $x\in(X,2X]$, $X=\lfloor\sqrt Y\rfloor$ ([`tail.py`](../gap/h299/tail.py), [`heldout.py`](../gap/h299/heldout.py), $3000$ drawn with seed $20261227$):

| | $n=10$ | $n=100$ | $n=1000$ |
|---|---|---|---|
| median $V/n$, $10^{9}$ / $10^{10}$ / $10^{12}$ | $0.267$ / $0.266$ / $0.264$ | $0.0575$ / $0.0563$ / $0.0563$ | $0.0104$ / $0.0100$ / $0.0100$ |
| mean $V/n$, same | $0.552$ / $0.582$ / $0.556$ | $0.447$ / $0.500$ / $0.539$ | $0.408$ / $0.266$ / $0.627$ |
| **mean / median** | $2.07$ / $2.19$ / $2.11$ | $7.77$ / $8.87$ / $9.58$ | $39.3$ / $26.7$ / $62.7$ |

Independent terms would give $V/n=1$ at every $n$. The median collapses like $n^{-0.7}$ while the mean stays $O(1)$: **both P2 and P3 hold, and they can only both hold if the distribution of $V$ over $\beta$ is heavy-tailed**, which the third row shows directly. The mean is carried by the rare $\beta$ close to rationals with small denominators, where the rotation nearly closes and $V$ approaches $n^2$; the typical $\beta$ gives the Ostrowski behaviour.

### 3. The factor $2.8$, quantitatively

$\mathbb E B^2$ is a mean; a measured typical $|B|$ is a median. The mismatch between them is $\sqrt{\text{mean}/\text{median}}$ of $V$ ([`ratio.py`](../gap/h299/ratio.py)):

| $n$ | $20$ | $47$ | $100$ | $200$ | $500$ |
|---|---|---|---|---|---|
| $\sqrt{\text{mean}/\text{median}}$, $10^{10}$ | $1.77$ | $\mathbf{2.33}$ | $\mathbf{2.99}$ | $3.71$ | $4.78$ |
| $\sqrt{\text{mean}/\text{median}}$, $10^{12}$ | $1.81$ | $\mathbf{2.44}$ | $\mathbf{3.24}$ | $4.34$ | $6.12$ |

Section 342's runs have median length $\approx47$ and it reported agreement to $4$–$16\,\%$ *at* median run length and an over-prediction of $\mathbf{2.8}$ *when long runs are included*. The table gives $2.33$–$2.44$ at $n=47$ and $2.99$–$3.24$ at $n=100$: **$2.8$ sits exactly between them**, which is where its run-length distribution lives. Median $V$ grows only from $3.58$ to $8.58$ as $n$ goes $20\to500$ (factor $2.4$ for a factor $25$ in $n$) while mean $V$ grows $11.2\to195.8$, nearly linearly. Nothing is left over for a discrepancy-theory effect: the $2.8$ **is** the growth of mean over median.

The same disposes of section 337. Real window sums of $\psi(\alpha_x)$ over the band, exact integer residues, give $Q=\text{median}|S|/\sqrt{n/12}$ of $0.213$ ($10^9$), $0.203$ ($10^{10}$), $0.206$ and $0.133$ ($10^{12}$, $n=100,1000$) — **section 337's $Q\approx0.30$, reproduced by a pure rotation sum carrying no arithmetic at all.** $R=\text{median}|S|/\sqrt{\mathbb E S^2}$ is $0.227$ and $0.159$ at the two larger scales against the half-normal $0.6745$.

### 4. The two objects are not the same, and the first piece is the worst case

Section 342 identified its $2.8$ with section 337's $2.2$ as "the same super-cancellation from a second direction". **That identification is false**, and P7 shows why. At the band top $\beta_{\text{first}}=Y/X^2$ is $1.000000000$, $1.000048192$, $1.000049118$, $1.000002000$ at $Y=10^{12}$, $1\,112\,743\,072$, $10^9$, $999\,999\,999\,989$: $\beta\to1$, the rotation step is $\equiv0$, consecutive terms are almost identical and $V\to n^2$ — at $Y$ a perfect square, exactly $V=n^2$, since $\{d\beta\}=0$ and $r(d)=1$ for every $d$. Relative to the band median, $V/n$ at the first piece is $37.9$, $1777$, $99\,979$ times larger at $n=10,100,1000$. **In the rotation picture the first piece has no cancellation whatever**, so section 337's super-cancellation — measured *at* the first piece, on the quadratic sequence $(t^2+c)\bmod x_0$ — cannot be this mechanism.

What is true is stronger and simpler: **both sequences are heavy-tailed, so both show the same artefact.** For the quadratic sequence at $x_0=10^6,10^7$ and the primes above them ([`quad.py`](../gap/h299/quad.py)), $R=0.237,0.168,0.233,0.075,0.274,0.078,0.255,0.307$ and $Q=0.11$–$0.22$, against a rotation control at the same $n$ giving $R=0.217,0.109$. P5 holds: the quadratic object is heavy-tailed too, which is why section 337's statistic reads the same on it, and why the effect survived at prime $x_0$ — it was never about the factorisation of $x_0$, and it was never about $\psi$'s arithmetic.

### 5. The block constant, and the one small theorem

For a general block $x\in(X,cX]$, $\beta\in[c^{-2},1)$ with density $\tfrac12\beta^{-3/2}/(c-1)$, so $\mathbb E\beta=1/c$ and $\mathbb E\beta^2=(c^2+c+1)/(3c^3)$, and since $\beta<1$ there is no wrap at $h=1$:

> **Proposition BC.** $\displaystyle g(c):=\mathbb E\,r(1)=1-\frac4c+\frac2{c^2}+\frac2{c^3}$, with $g(2)=-\tfrac14$ (Corollary B), $g(\tfrac32)=-\tfrac5{27}$, $g(\tfrac52)=-\tfrac{19}{125}$, $g(3)=-\tfrac1{27}$, and $g\to1$ as $c\to1^+$ and as $c\to\infty$. Its minimum is at $2c^2-2c-3=0$, i.e. $c^{\ast}=\tfrac{1+\sqrt7}2=1.8228757$, where $g(c^{\ast})=-0.2622606$.

**No block gives a constant below $-\tfrac12$** (exact rationals plus a scan of $300\,000$ values of $c$ in $(1,31]$, minimum $-0.2622606$ at $c=1.8229$). A power saving would need $\rho\le-1/\nu=-\tfrac12$; the block parameter cannot deliver it, and the band's own $c=2$ is already within $5\,\%$ of the best any block can do. **P8 holds.** This closes the block parameter, which section 342 left open as "scale-free but not universal".

### 6. What this leaves for Hypothesis K

Section 328 states K as square-root cancellation in the $k$-sum at generic pieces. Section 342 called Proposition R orthogonal to K; this section says something sharper about section 337, which had been the one place a stronger-than-square-root cancellation was on record. **There is no super-cancellation to explain.** The pair and autocovariance structure of the narrow-passage sum is now fully accounted for: a two-point law that is exact (Proposition R), a band constant that is exact and optimal over blocks (Proposition BC), and a variance distribution whose heavy tail explains every statistic that looked anomalous. That is the **fifth** independent closure of the elementary degrees of freedom, after the triangle inequality at one $Y$ (284), averaging in $Y$ (324), the absence of a computable $k$-statistic above an $8\,\%$ sign bias (324), and the pair structure (339, 342). Nothing in any of them is evidence for K.

### Clauses

**P2, P5, P8 hold. P1, P3, P4, P7 fail as registered, and P6 is untested.**

- **P1 fails on its tolerance, not its content.** I registered relative error $<10^{-6}$ without deriving the truncation error of my own evaluation; the $m$-sum converges like $1/M$ and $M=2\cdot10^5$ can only reach $5\cdot10^{-4}$. The identity itself is verified ([`conv.py`](../gap/h299/conv.py)). This is the registration fault the project keeps making — a bound asserted from the formula's shape rather than from the computation that tests it.
- **P3 fails on its second half.** The mean is linear as predicted, but $K=1+2\sum_{d\le D}\mathbb E_\beta r(d)$ does **not** converge to three digits: $+0.4976,\,+0.5001,\,+0.5481,\,+0.5541,\,+0.4401,\,+0.3803,\,+0.2859$ at $D=1,10,50,100,500,1000,5000$. I registered convergence while the body of my own argument says the series is not absolutely convergent — I contradicted myself inside one registration.
- **P4 fails its monotonicity clause at $10^9$** ($R=0.563,\,0.288,\,0.547$) because $n=1000$ there leaves only $31$ windows. Its size clause holds at both larger scales ($0.227$, $0.159$ against a registered $<0.5$). Registered without a sample-size derivation.
- **P7 fails by four to five orders of magnitude, in the direction opposite to the one I guarded against.** I registered the first piece as *not atypically favourable*, expecting section 334's endpoint effect to make it favourable; $\beta_{\text{first}}\approx1$ makes it maximally **unfavourable**. The failure is the section's most useful single fact.
- **P6 is untested.** It needs run-level $(L,\beta)$ pairs from `passlib.py`, and its premise dissolved first: the $2.8$ is fully accounted for in item 3 with no appeal to any $L$–$\beta$ dependence, so the test it specified no longer discriminates anything. Stated as untested rather than quietly dropped.

**Held out ($Y=10^{12}$, verdict hashed at 18:57:54 UTC before the run).** Of four pre-stated ranges, two hold and two miss narrowly, **both toward more cancellation than I predicted**: median $V/n=0.01000$ in $[0.005,0.020]$ ✓; mean/median $=62.7$ above $15$ ✓; mean $V/n=0.627$ against $[0.20,0.60]$ ✗; real-window $Q=0.133$ against $[0.15,0.50]$ ✗.

**One design fault, disclosed.** My windows tile from $x=X+1$, so at $n=10$ with $3000$ windows I cover only the first $3\,\%$ of the band — the endpoint. At $Y=10^{12}$ that corner gives $Q=1.87$ and $R=0.79$, *above* the independent null, because $\beta\approx1$ there (item 4) and $Y$ is a perfect square. The $n=10$ row of the held-out real-window table is therefore a measurement of the first piece, not of the band, and section 334's lesson applies to my design exactly as it did to the referee's.

**Owed.** The decay exponent of median $V$ in $n$ is measured ($\approx n^{0.27}$–$n^{0.3}$) and not derived; the Ostrowski bound predicts polylog, and the gap between $\log^2 n$ and $n^{0.3}$ over two decades is unexplained. Whether it is the band's $\beta$-density mixing scales, or genuinely a power, is open.

Score **47**, unmoved: two anomalies removed and one parameter closed, none of it moving the exponent.

**Process note.** My commit `8431e5f8` swallowed section 343's log text — that fork had appended its 121 lines to `GAP_25DEC.md` but not yet committed when I staged the file, so my `git add` of the whole file took them. Its own commit `a6771437` therefore carries only its folder. Nothing is lost and no registration is affected; it is the same fault section 341 reported from the other side, and it is now the third time tonight. Staging named paths is not enough when the named path is a file two forks append to: the remedy is to append and commit in one step, or to append only after checking `git diff` on that file is empty. I also appended before 343 landed, leaving the log in the order 342, 344, 343; I moved 343 back in front and verified the line multiset is unchanged.
