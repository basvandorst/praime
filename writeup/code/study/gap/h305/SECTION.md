## 350. Is Hypothesis K$'$ provable? **No, and the exact step that fails is a dichotomy on the passage indicator — but the hypothesis point 48 actually needs is weaker than K$'$, it is a mean square per octave, and that is measured true at a stable constant $1.4$.** Square-root cancellation *is* obtainable here, against my brief's expectation: the full interval satisfies $|\sum_{X<x\le2X}e(mY/x)| = 0.355\,Y^{1/4}$ flat in $m$ at four scales, and the classical second-derivative test proves it. All the difficulty is in restricting from the interval to $N$ (h305, registered $20{:}14$ UTC before any run, verdict hashed before the held-out $10^{12}$; [`../gap/h305/PREDICTION.txt`](../gap/h305/PREDICTION.txt), [`VERDICT_BEFORE_HELDOUT.txt`](../gap/h305/VERDICT_BEFORE_HELDOUT.txt), [`xl.py`](../gap/h305/xl.py), `sct.py`, `harm.py`, `prof.py`, `frac.py`, `heldout.py`, `valid.py`, six json)

Section 347 refuted K and repaired it to **K$'$**: $|T_m|\ll Y^{1/4+\varepsilon}$ uniformly in $Y$,
block and $m$, with $T_m=\sum_{x\in N}e(mu_x)$. Point 48 follows from K$'$, so K$'$ is now the
project's single load-bearing analytic statement. §343 had priced the classical machinery against
K's *weighted* form and found the weight's total variation fatal; K$'$ carries no weight, which is
why it was worth asking again.

**0. Machinery.** My own per-$x$ code ([`xl.py`](../gap/h305/xl.py)), written to passlib's
definitions, reproduces **all six** published h180/h280 figures at $Y=10^{10}$ exactly:
$\mathrm{npass}=961$, narrow $=956$, narrow net $-17.41970046697554$, all-passage
$\sum|B|=786.8358777512076$, narrow $\sum|B|=636.5297847669748$, narrow rms $1.038876032783703$
([`valid.py`](../gap/h305/valid.py)). §347's warning about the two labels is confirmed from the
other side: the published $786.84$ is the **all-passage** figure and $636.53$ the narrow one.

**1. The structure of $N$, measured at four scales** ([`sct.py`](../gap/h305/sct.py),
[`frac.py`](../gap/h305/frac.py)). $N$ is a union of $P$ narrow passages:

| | $10^8$ | $10^9$ | $10^{10}$ | $10^{12}$ **held out** |
|---|---|---|---|---|
| $P$ | $208$ | $442$ | $956$ | $4472$ |
| $P/Y^{1/3}$ | $0.4481$ | $0.4420$ | $0.4437$ | $0.4472$ |
| mean narrow $\ell$ | $44.35$ | $65.26$ | $95.85$ | $212.86$ |
| $\ell/Y^{1/6}$ | $2.0586$ | $2.0638$ | $2.0651$ | $2.1286$ |
| median $\lvert f''\rvert\ell^2$ at $m=1$ | $0.05587$ | $0.03935$ | $0.02537$ | $0.01204$ |
| that $\times\,Y^{1/6}$ | $1.2038$ | $1.2444$ | $1.1775$ | $1.2040$ |
| $\max \lvert f''\rvert\ell^2$ at $m=1$ | $10.13$ | $10.49$ | $8.19$ | $12.70$ |

$P=0.447\,Y^{1/3}$ to within $1.4\%$ over four decades, against the derived
$\sum_{k\le K_0}\varphi(k)\sim(3/\pi^2)K_0^2 = 0.398\,Y^{1/3}$ (P1, exponents $0.3274$, $0.3350$);
$\ell = 2.06\,Y^{1/6}$ (P2, exponents $0.1678$, $0.1669$ against $1/6=0.1667$).

**2. There is no curvature to exploit on a typical passage (P3), and this is a derivation, not a
fit.** On a passage with $(k,n,j)$ fixed, $\beta=Y/x^2-n$ and $k\beta-j$ are smooth, so
$$u_x \;=\; \{Y/x\} - 1 + \frac{k^2Y}{x^3} \pm\Bigl(\frac{kY}{x^2}-kn-j\Bigr),$$
a Laurent polynomial in $1/x$ whose leading term is $Y/x$; the other two contribute $O(k\gamma)
= O(Y^{1/6-1/2}) = O(Y^{-1/3})$. Hence for $f = mu_x$ on a passage, $f''\sim 2mY/x^3\asymp
2mY^{-1/2}$, and the total second-order phase variation across a passage is
$$\lvert f''\rvert\ell^2 \;=\; 1.21\,m\,Y^{-1/6} \qquad\text{(median; }1.204,\,1.244,\,1.178,\,1.204\text{ over four decades, }3\%\text{)},$$
**below $1$ for every $m \ll 0.85\,Y^{1/6}$.** So on the typical passage the phase is linear to
$o(1)$ and the passage sum **is** a geometric series — which is exactly §324's Dirichlet kernel,
here *derived from the curvature* rather than observed. All cancellation must therefore come from
across passages, which is precisely where K lived.

The median/maximum split explains §347's open question. The fraction of passages with
$\lvert f''\rvert\ell^2>1$ is $6.25\%,\,4.30\%,\,3.03\%,\,1.50\%$ at $m=1$ — about $1.3\,Y^{-1/6}$,
so $\asymp Y^{1/6}$ passages in absolute number — but they are the **long** ones and carry
$28.7\%,\,22.2\%,\,17.8\%,\,13.1\%$ of the $x$'s, and the worst has $\lvert f''\rvert\ell^2 \approx
8$–$13$ already at $m=1$. **An aggregate test is dominated by those, which is why §347's $m^{\ast}$
is $2$–$4$ and not $Y^{1/6}$.** The $50\%$ crossover is where the derivation puts it: at
$Y=10^{10}$ ($Y^{1/6}=46.4$) the fraction is $33.2\%$ at $m=16$ and $58.8\%$ at $m=64$.

**3. The interval does satisfy K$'$, measurably and provably (P4, first clause).** Dropping the
narrow restriction, $I_m = \lvert\sum_{X<x\le 2X}e(mY/x)\rvert$ (phase taken as $m(Y\bmod x)/x$, so
exact):

| | $10^8$ | $10^9$ | $10^{10}$ | $10^{12}$ **held out** |
|---|---|---|---|---|
| $I_1/Y^{1/4}$ | $0.35768$ | $0.35564$ | $0.35485$ | $0.35396$ |
| fitted exponent of $I_m$ in $m$, $m\le64$ | $0.0917$ | $0.0976$ | $-0.0372$ | $0.0363$ |
| median $I_m/(\sqrt m\,Y^{1/4})$ | $0.1635$ | $0.1885$ | $0.1665$ | $0.1743$ |

$I_m = 0.355\,Y^{1/4}$, stable to $1.0\%$ over **four** decades, and **flat in $m$**. For
$f(x)=mY/x$ on $x\asymp\sqrt Y$ we have $\lvert f''\rvert\asymp mY^{-1/2}$, so the second-derivative
test gives $\lvert f''\rvert^{1/2}X+\lvert f''\rvert^{-1/2}\ll(\sqrt m+1/\sqrt m)\,Y^{1/4}$:
**K$'$ restricted to the interval is a theorem for $m\le Y^{\varepsilon}$, by van der Corput alone.**
Two things follow. (i) My brief's expectation that square-root cancellation is unobtainable from
exponent pairs is **wrong here**, and the reason is a change of parameter, not of method: for $T_m$
the first-derivative size is $y=m$, where §343's $y$ was $Y^{1/3}$, so the pair $(1/2,1/2)$ — "worse
than trivial" in §343's table — is the right tool at $y=m$. (ii) The truth is *better* than the
proof: flat, not $\sqrt m$. **So the whole difficulty of K$'$ is the restriction from the interval
to $N$, and nothing else.**

**4. The exact step that fails: a dichotomy on the indicator.** $1_N$ is a $0/1$ weight with $2P$
jumps, and there are two ways to handle it; both are priced and both fail.

> **(a) Cut $N$ into its passages.** Each contributes
> $\lvert f''\rvert^{1/2}\ell+\lvert f''\rvert^{-1/2} = \sqrt{2m}\,Y^{-1/4}\ell + Y^{1/4}/\sqrt{2m}$,
> and summing over $P$ passages gives
> $$\lvert T_m\rvert \;\ll\; 2.93\sqrt m\,Y^{-1/12}\;+\;0.316\,\frac{Y^{7/12}}{\sqrt m}.$$
> The endpoint term dominates. It exceeds the trivial $\lvert N\rvert = Y^{1/2}$ for all
> $m<Y^{1/6}$ — indeed by item 2 the per-passage endpoint term alone exceeds the trivial $\ell$
> whenever $m\le Y^{1/6}/2$ — and reaches $Y^{1/4}$ only for $m\gtrsim 0.1\,Y^{2/3}$.
>
> **(b) Expand the indicator in Fourier.** This reinstates $w_{m,k}(j)$ and with it §343's measured
> obstruction: $\mathrm{TV}\asymp k\cdot\mathrm{mean}\lvert w\rvert$ at four scales, so Abel costs a
> factor $k$.

Horn (a) is the cost of $P\asymp Y^{1/3}$ boundaries; horn (b) is the cost of their Fourier dual. The
two are the same obstruction seen twice, and **the relation between K and K$'$ is now exact rather
than rhetorical**: for $m\le m^{\ast}$ the passage sums *are* Dirichlet kernels (item 2), so K$'$
reduces to K's weighted sum and dies by §343; for $m>m^{\ast}$ the kernels fail and K$'$ is a
genuinely different sum, but horn (a) binds it instead. Since the octave profile of item 6 puts
$94$–$99\%$ of the weight at $m>m^{\ast}$, most of K$'$ is **not** K — it is the other horn.

**5. The large sieve gives the mean square only far outside the useful range (P5, P7).** The dual
form of Montgomery's inequality gives $\sum_{m\le M}\lvert T_m\rvert^2 \le (M+\delta^{-1})\lvert
N\rvert$ with $\delta$ the minimum gap of $\{u_x\}$ mod $1$, which is $\ll M\lvert N\rvert$ only for
$M\gg\delta^{-1}$. **No measurement is needed for the first half of the verdict:** $\lvert N\rvert$
points in $[0,1)$ force $\delta^{-1}\ge\lvert N\rvert\asymp Y^{1/2}$, so even with *perfect* spacing
the inequality says nothing for $M\ll Y^{1/2}$. Measured, it is worse:

| | $10^8$ | $10^9$ | $10^{10}$ | $10^{12}$ **held out** |
|---|---|---|---|---|
| $\delta^{-1}/\lvert N\rvert$ | $20464$ | $61934$ | $36586$ | $755837$ |
| $\delta^{-1}/\lvert N\rvert^2$ | $2.218$ | $2.147$ | $0.399$ | $0.794$ |
| loss factor $(M+\delta^{-1})\lvert N\rvert\big/\sum\lvert T_m\rvert^2$ | $6.7\cdot10^4$ | $6.6\cdot10^5$ | $1.2\cdot10^6$ | $9.8\cdot10^8$ |
| fraction of consecutive gaps $<1/M$ | $0.980$ | $1.000$ | $1.000$ | $1.000$ |

$\delta^{-1}\asymp\lvert N\rvert^2\asymp Y$, so the threshold is $M\gtrsim Y^{5/6}$. At $M=2000$,
$98$–$100\%$ of consecutive gaps lie **below** $1/M$: at that resolution the large sieve cannot
separate the points at all and degenerates to the trivial bound, which the loss factors of $10^5$–$10^9$
record. (Deleting the close pairs does not rescue it: with essentially every gap below $1/M$, one
would have to delete a positive proportion of $N$.)

**6. What Theorem N actually needs — and here the news is good.** $W=\sum_m\lvert T_m\rvert/(\pi m)$
is spread **uniformly across dyadic octaves** ([`prof.py`](../gap/h305/prof.py)): at $10^{10}$ the
shares are $0.26\%$ ($m=1$), $0.67\%$, $6.70\%$, $10.75\%$, $8.52\%$, $10.12\%$, $14.67\%$,
$11.39\%$, $12.18\%$, $12.70\%$, $12.06\%$, and the same flat profile holds at $10^8$ and $10^9$. No
single $m$ dominates, and the small-$m$ end carries *less* than its share (§347's suppression). So
$$\textbf{Theorem N needs the mean square per octave, } \sum_{m\sim M}\lvert T_m\rvert^2 \ll M\lvert N\rvert\,Y^{\varepsilon}\ \text{ for every dyadic } M\le M_0,$$
by Cauchy–Schwarz on each octave — **not** the pointwise bound K$'$, and **not** §347's logarithmic
maximum, which is nice and not needed. Measured
$\sum_{m\le M}\lvert T_m\rvert^2/(M\lvert N\rvert) = 1.417,\,1.360,\,1.404$ at $M=2000$ and $1.221$
at the held-out $10^{12}$ ($M=600$): the required bound is **true at a stable constant $\approx1.4$**,
and that constant is now the whole of the project's analytic conjecture.

The constant is not an excess over §347's floor — it **is** §347's floor, restated. If $T_m$ is a
complex Gaussian then $|T_m|$ is Rayleigh, and a Rayleigh variable whose *median* sits at
$\sqrt{|N|}$ has mean square $|N|/\ln 2 = 1.4427\,|N|$. Taking §347's own median measurement as
input ([`ray.py`](../gap/h305/ray.py)), the predicted $R_{\rm diag}$ is $1.3565$, $1.3830$, $1.3730$
against my measured $1.4171$, $1.3595$, $1.4044$ — agreement to $4.5\%$, $1.7\%$, $2.3\%$. So
§347's "the harmonics sit on the random-phase floor" and K$''$'s constant $1.4$ are one measurement
in two forms, and the Rayleigh model that connects them is confirmed to a few percent.

> **Hypothesis K$''$ (proposed).** $\sum_{m\sim M}\lvert T_m\rvert^2 \ll M\lvert N\rvert\,Y^{\varepsilon}$
> for every dyadic $M\le M_0$, uniformly in $Y$ and the block.

K$''$ is implied by K$'$ and implies point 48; it is weaker than K$'$ (it permits individual $m$ to
exceed the floor by $\sqrt M$, and §347 measured the true excess as $\sqrt{\ln M}$); and it is the
honest form, because it is what the proof consumes.

**7. Answer to the question asked. Point 48 does *not* follow from the mean-square form alone** as
the large sieve supplies it. On a dyadic octave Cauchy–Schwarz gives
$\sum_{m\sim M}\lvert T_m\rvert/m\ll\sqrt{\lvert N\rvert(1+\delta^{-1}/M)}$, which is $\sqrt{\lvert
N\rvert}=Y^{1/4}$ only for $M\ge\delta^{-1}$ and $\lvert N\rvert/\sqrt M$ below it; summing over
octaves is dominated by the smallest $M$ and totals $\asymp\lvert N\rvert=Y^{1/2}$, not $o(Y^{1/3})$.
With ideal spacing the large sieve settles only $m\gg Y^{1/3}$; with the measured spacing, only
$m\gg Y^{5/6}$. The gap between the large sieve and the truth is a factor $10^5$–$10^9$, and it is
the whole content of K$''$.

**Status line for point 48** (proposed; `notes/PLAN_GAP_25DEC.md` and
`notes/PAPER_BARRIER_27DEC.md` untouched): *48 is conditional on Hypothesis K$''$ — a mean square per
dyadic octave, $\sum_{m\sim M}|T_m|^2\ll M|N|Y^{\varepsilon}$ — which is weaker than §347's K$'$,
is what Theorem N's proof consumes, and is measured true at a constant $1.22$–$1.42$ at four scales.
Neither route to it is open: the full interval satisfies it provably by the second-derivative test,
but restricting to the narrow set costs either $P\asymp0.447\,Y^{1/3}$ endpoint terms or §343's
weight, and the large sieve cannot resolve $|N|\asymp Y^{1/2}$ points at any $M\ll Y^{5/6}$.*

**Clauses.** P1, P2, P3, P7, P8 hold; **P4, P5, P6 fail in part, and two of the three failures are
the registration fault this plan keeps making.**
- **P4's second clause fails, and fails its own falsifier.** I registered the exponent of $I_m$ in
  $m$ as $[0.3,0.7]$ with falsifier $[0.15,0.85]$, derived from van der Corput's $\sqrt m$; measured
  $0.0917,\,0.0976,\,-0.0372$ and $0.0363$ held out. The bound is an upper bound and I registered it
  as a prediction of the truth. The first clause (median ratio in $[0.10,4.0]$) holds.
- **P5's second clause fails at two of three** ($\delta^{-1}/\lvert N\rvert^2 = 2.218,\,2.147$
  against a registered $[10^{-4},2]$; held out $0.794$ holds). The minimum of $\lvert N\rvert$ gaps
  is exponentially distributed, so this ratio has spread of order $1$ in its own normalisation and
  three draws of $0.4$–$2.2$ are exactly what it should give — **I registered a band without
  deriving its spread.** P5's first clause holds by four orders of margin.
- **P6 fails by its letter at two of three** ($1.417,\,1.404$ against $[0.7,1.4]$), holds against
  its falsifier $[0.4,2.5]$. My band ignored the median-versus-mean-square correction for a
  Rayleigh variable: §347 measured the *median* $\lvert T_m\rvert$ at the floor, and the *mean
  square* of a Rayleigh variable whose median sits at $\sqrt{\lvert N\rvert}$ is $1/\ln 2 = 1.44$
  times $\lvert N\rvert$, i.e. $1.4427$. The measured $1.36$–$1.42$ **is** that constant, not an
  excess, and `ray.py` confirms the link from §347's median to my mean square to $1.7$–$4.5\%$. Same fault
  twice, and the third median-versus-mean story of the evening after §344 and item 2 above.
- Registered priors: "neither route works, obstruction is the passage structure" $0.72$ — the
  outcome, but with a positive I had not listed (the interval case being *provable*, which localises
  the obstruction entirely in $1_N$).

**Held out, all five hold** — H1 $0.4472\in[0.25,0.70]$; H2 median $0.01204<0.5$; H3
$0.1743\in[0.10,4.0]$; H4 $7.6\cdot10^5\ge3$; **H5 $R_{\rm diag}=1.221\in[0.7,1.4]$, against my own
expectation, recorded in `VERDICT_BEFORE_HELDOUT.txt`, that it would fail on the same $1.4$ boundary.**

**Owed.** (i) The held-out $R_{\rm diag}$ used $M=600$ where the open scales used $M=2000$, for
runtime; the two are not strictly comparable and part of the drop from $1.40$ to $1.22$ may be that.
(ii) Horn (b) of the dichotomy is argued here and measured in §343, not re-measured. (iii) $I_m$'s
flatness is established only for $m\le64$. (iv) The dichotomy covers the two standard treatments of
an indicator weight; it is **not** a proof that no method can do better, and should not be quoted as
one. (v) Montgomery's inequality is used in its textbook form and cited from memory of the standard
statement, not fetched — it is not at §341's primary standard.
