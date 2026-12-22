# Round 207: iterate the duality (22 Dec 2026)

**In short.** The explicit formula exchanges the log-prime-powers and the zero ordinates. The question
was whether the zeros can be fed back in as "log-primes", what the fixed points are, and where the primes
sit. Answer:

1. The linear duality is an involution: the dual of the zeros is the primes again (Landau, Cramér;
   measured). No dynamics.
2. The nonlinear step "zeros of the Euler product" cannot be applied to the zeros: the Euler product over
   the zeros lives in $\Re s > 0$ and has a singularity at every $i\,(a/b)\ln p$ (dense on the axis;
   heuristic, three residues measured).
3. A density-matching repair gives a Beurling prime system whose prime count deviates from Riemann's
   $R(x)$ by exactly $S(T)$. Its zeta function is $\frac{s}{s-1}e^{H(s)}$ with $H$ analytic in
   $\Re s > 0$: no zero at all (proved, unconditional). The iteration stops after one step.
4. On the level of counting functions the true duality is a Legendre transform. The pair
   (integers at $\ln n/4\pi$, zeros) meets Kulikov's bound with slack $-5/4 + 2S(W)$; the unique
   self-dual point is the Radchenko-Viazovska pair $\pm\sqrt n$; the primes sit at the far end.

Registration: [round207.txt](../../../data/study/preregister/round207.txt). Code:
[r207.py](../r207.py), check [r207_check.py](../r207_check.py). Data:
[r207.json](../../../data/study/r207.json). All ten rules passed; three slips are listed at the end.

Labels: **proved** (derivation in this note), **literature** (theorem of the cited paper; "abstract" or
"full text" says what was read), **heuristic**, **computed** (r207.py, confirmed by r207_check.py).

## 1. Prior art

| Source | What it gives | Read |
|---|---|---|
| Dyson, Birds and Frogs (2009) | under RH the zeros are a one-dimensional quasicrystal; proposal: classify these | secondary sources |
| Guinand, Acta Math. 1959 | summation formulas with discrete support on both sides, among them a self-dual one on $\pm\sqrt n$; the series $\sum\gamma^{-s}$ | via Meyer and Voros |
| Meyer, PNAS 2016 | crystalline measures (locally finite support and spectrum) that are not combinations of Dirac combs | abstract |
| Lev-Olevskii, Invent. 2015 | support and spectrum both uniformly discrete $\Rightarrow$ finite sum of Dirac combs on one lattice | from memory, not re-read |
| Kurasov-Sarnak 2020 | positive crystalline measures and Fourier quasicrystals from pairs of stable polynomials; the explicit formula does not give a Fourier quasicrystal, even under RH | abstract and secondary |
| Olevskii-Ulanovskii 2020 | unit-mass Fourier quasicrystals = zero sets of real-rooted exponential polynomials | from memory |
| Gonçalves 2023; Gonçalves-Vedana 2025 | classification of all Fourier summation formulas by almost periodic functions of Nevanlinna class; Selberg's trace formula is covered | abstracts |
| Radchenko-Viazovska 2019 | $f$ even Schwartz is determined by $f(\sqrt n)$, $\hat f(\sqrt n)$ | via KNS |
| Bondarenko-Radchenko-Seip 2020 (BRS) | interpolation bases for functions analytic in a strip with nodes $\ln n/4\pi$ and the zeros of $\zeta$ | abstract; statement as quoted in KNS |
| Kulikov 2021 | any interpolation formula has $n_\Lambda(R_1)+n_M(R_2)\ge 4R_1R_2 - C\ln^{2+\varepsilon}(4R_1R_2)$; "closely matches" RV and BRS | abstract |
| Kulikov-Nazarov-Sodin 2023 (KNS) | supercritical pairs are uniqueness pairs, subcritical pairs are not | full text, sections 1-2 |
| Landau 1911; Cramér 1919 | $\sum_{0<\gamma\le T}x^{\rho} = -\frac{T}{2\pi}\Lambda(x)+O(\ln T)$; $V(z)=\sum e^{\rho z}$ continues with poles at $\pm\ln p^m$ | from memory |
| Voros 2003, 2010; Delsarte; Chakravarty | $\sum\gamma^{-w}$: double pole at 1, simple poles at $-1,-3,\dots$, value $7/8$ and derivative at 0 | Voros, full text (first 100,000 characters) |
| Hilberdink 2005; Broucke-Debruyne-Révész 2024 | Beurling systems with $\psi(x)=x+O(x^{\alpha})$, $N(x)=\rho x+O(x^{\beta})$ have $\max(\alpha,\beta)\ge 1/2$ | secondary (abstract of BDR) |

Verdict. The duality itself, its self-dual cases and the density thresholds are classical or recent
literature. Searches for "zeta of the zeros", "zeros as primes", "Euler product over zeros" found the
secondary zeta functions $\sum\gamma^{-s}$ (additive, not an Euler product) and no iteration of the
zero-prime map. The statements marked "ours" below are small: an obstruction, one clean theorem about
the repaired image, and a placement of the primes on the critical curve.

## 2. The map

Notation. For a discrete set $A\subset(0,\infty)$ with $\sum_{a} e^{-a\sigma}<\infty$ for $\sigma>\sigma_0$:

$$P_A(s)=\sum_{a\in A}e^{-as},\qquad \ln Z_A(s)=\sum_{k\ge 1}\frac{P_A(ks)}{k},\qquad Z_A(s)=\prod_{a\in A}\left(1-e^{-as}\right)^{-1}.$$

The primes are $A=\{\ln p\}$, $Z_A=\zeta$. The map in question is $N(A)=\{\gamma>0: Z_A(\tfrac12\sigma_0+i\gamma)=0\}$
(with $\sigma_0$ the abscissa).

### 2.1 The linear duality is an involution (literature, computed)

For a tempered measure the double Fourier transform is the reflection. For the zeros this reads: the
dual of $\sum_\gamma\delta_\gamma$ has atoms at $\pm\ln p^m$ again. Concretely, with
$F(s)=\sum_{\gamma>0}e^{-\gamma s}=P_{\{\gamma\}}(s)$, Landau's formula and partial summation give

$$\lim_{\sigma\to0^+}\sigma\,\Re F(\sigma+i\tau)=-\frac{\Lambda(e^{\tau})}{2\pi e^{\tau/2}}$$

(Cramér: $F$ continues across $\Re s=0$ with simple poles at $\pm i\ln p^m$). **Computed** (R3,
$\sigma=0.002$, 40,000 zeros):

| $q=e^\tau$ | 2 | 3 | 4 | 5 | 7 | 8 | 9 | 11 | 6 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| measured | $-0.0768$ | $-0.0993$ | $-0.0532$ | $-0.1124$ | $-0.1144$ | $-0.0362$ | $-0.0553$ | $-0.1118$ | $0.0024$ | $0.0031$ | $0.0033$ |
| $-\Lambda(q)/2\pi\sqrt q$ | $-0.0780$ | $-0.1009$ | $-0.0552$ | $-0.1146$ | $-0.1171$ | $-0.0390$ | $-0.0583$ | $-0.1151$ | 0 | 0 | 0 |

The remainder is $+1.2\sigma$ to $+1.6\sigma$ (at $q=6$: $0.0012,\ 0.0024,\ 0.0047$ for
$\sigma=0.001,\ 0.002,\ 0.004$), the regular part of $F$. So the additive object $P_A$ of the zeros does
continue, and returns the primes: period 2, no dynamics.

### 2.2 The Euler product over the zeros (proved asymptotics; heuristic boundary)

Take $A=\{\gamma_n\}$. $P_A=F$ converges for $\Re s>0$, so $Z_A$ is analytic and zero-free there.

**Growth at $s\to0^+$ (proved from Voros' pole data, computed).** Mellin: for $c>1$,
$\ln Z_A(s)=\frac{1}{2\pi i}\int_{(c)}\Gamma(w)\zeta(w+1)D(w)s^{-w}dw$, $D(w)=\sum\gamma_n^{-w}$.
$D$ has the polar part $\frac{1}{2\pi}\left[(w-1)^{-2}-\ln(2\pi)(w-1)^{-1}\right]$ at $w=1$, is regular at
0 with $D(0)=7/8$, and $\Gamma(w)\zeta(w+1)=w^{-2}+O(1)$ at 0. Residues at $w=1$ and $w=0$:

$$\ln Z_A(s)=\frac{\zeta(2)}{2\pi s}\left[\ln\frac1s-\gamma_E-\ln 2\pi+\frac{\zeta'(2)}{\zeta(2)}\right]+\frac78\ln\frac1s+D'(0)+O\left(s\ln\frac1s\right).$$

Voros: $D'(0)=\tfrac18\ln 8\pi-\tfrac12\ln\Xi(\tfrac12)=0.405909$. **Computed** (R4): the left side minus
the first two terms is $0.40662,\ 0.40733,\ 0.40877,\ 0.41167$ at $s=0.002,\ 0.004,\ 0.008,\ 0.016$
(main term 422.7 at $s=0.002$); linear extrapolation to $s=0$: $0.405900$. This is a partition-type
generating function: the "integers" of the zeros (finite sums of ordinates) grow like
$\exp(c\sqrt{x\ln x})$, not like $e^x$.

**Singularities on $\Re s=0$ (heuristic, computed).** $\ln Z_A=\sum_k F(ks)/k$, and $F(ks)$ has a pole
where $k\tau=\ln p^m$. At $\tau=(a/b)\ln p$ (lowest terms) the terms $k=jb$, $m=ja$ add with one sign:

$$\lim_{\sigma\to0^+}\sigma\,\Re\ln Z_A\left(\sigma+i\tfrac ab\ln p\right)=-c\left(\tfrac ab,p\right),\qquad c\left(\tfrac ab,p\right)=\frac{\ln p}{2\pi b^2}\,\mathrm{Li}_2\left(p^{-a/2}\right).$$

| $\tau$ | $\tfrac12\ln2$ | $\tfrac12\ln3$ | $\ln2$ | $\ln6$ | $0.5$ |
|---|---|---|---|---|---|
| measured, extrapolated from $\sigma=0.001,\ 0.002$ | $-0.0240$ | $-0.0296$ | $-0.0985$ | $0.0009$ | $0.0006$ |
| $-c$ | $-0.0249$ | $-0.0303$ | $-0.0995$ | 0 | 0 |

(post-registration; the first two are not poles of $F$, only of the Euler product). The points
$i\,(a/b)\ln p$ are dense on the axis, each with $Z_A\sim(s-i\tau)^{-c}$, $c$ not an integer: a natural
boundary. Not proved: the terms $F(ks)$ with $k$ not a multiple of $b$ must be shown to add up to
$o(1/\sigma)$, which needs $\sum_\gamma e^{-\gamma\sigma}x^{i\gamma}$ for $x$ up to a power of $1/\sigma$,
beyond Landau's uniform range. So $N(N(\text{primes}))$ does not exist: there is no line
$\Re s=\sigma_0/2$ to look at.

**Domain of $N$ (literature).** $Z_A$ continues past its abscissa for: primes of number fields and the
Selberg class; curves over $\mathbb F_q$; graphs (Ihara); closed geodesics of hyperbolic surfaces
(Selberg); Beurling systems with $N(x)=\rho x+O(x^{\theta})$. For a generic $A$ the abscissa is a
natural boundary (Estermann 1928 and Dahlquist 1952 for Euler products built from $\zeta$; cited from
memory). In every case in the domain the image has the wrong growth to be in the domain again: lengths
count like $e^x/x$, zeros like $x\ln x$ (zeta), $x^2$ (Selberg) or $x$ (curves, graphs).

### 2.3 Finite and function-field models

**A finite set dies at the second step (proved).** $A=\{a_1,\dots,a_r\}$: $Z_A=\prod(1-e^{-a_js})^{-1}$
has no zeros and poles at $2\pi i m/a_j$, a union of $r$ lattices. Taking these as lengths,
$Z_{A'}(s)=\prod_j\prod_{m\ge1}(1-e^{-2\pi ms/a_j})^{-1}=\prod_j e^{-\pi s/12a_j}\,\eta(is/a_j)^{-1}$:
Dedekind eta functions, natural boundary $\Re s=0$. The same partition-type growth as in 2.2.

**Curves over $\mathbb F_q$ (honest verdict: no canonical rule).** The data $(N_1,\dots,N_g)\leftrightarrow
(\theta_1,\dots,\theta_g)$ is a finite bijection; the zeros are $s=\tfrac12+i(\theta_j+2\pi m)/\ln q$,
the lengths $d\ln q$. Two rules were considered.

- Angles as lengths: this is the finite set above. Not canonical (the angles are defined mod $2\pi$ and
  up to sign), and it dies at step two.
- Angles as a graph spectrum: a $(q+1)$-regular graph has Ihara zeta
  $\prod_\lambda(1-\lambda u+qu^2)^{-1}$ times a trivial factor, so $\lambda_j=2\sqrt q\cos\theta_j$ could
  be read as adjacency eigenvalues. A graph with a given spectrum need not exist and is not unique. One
  canonical instance exists (literature: Eichler, Mestre, Pizer): the Brandt matrix $B(p)$ of the
  supersingular $p$-isogeny graph in characteristic $\ell$ has the eigenvalues $\alpha_j+\bar\alpha_j$ of
  $X_0(\ell)/\mathbb F_p$. But there the angles are shared, not turned into lengths: two prime systems
  (points of the curve, primitive isogeny cycles) with the same zeros. It is an isospectral pair, not an
  iteration.

### 2.4 The repair by density matching (proved, computed)

Unfold: $x_n=N_s(\gamma_n)$, $N_s(T)=\theta(T)/\pi+1$. Re-space like primes with Riemann's function
$R(x)=\sum_k\frac{\mu(k)}{k}\mathrm{li}(x^{1/k})$, $R(1)=1$:

$$p'_n=R^{-1}(x_n+1),\qquad \pi'(x)=\#\{p'_n\le x\}.$$

**Step 1 (identity).** $\pi'(x)=N(T)$ with $N_s(T)=R(x)-1$, so $\pi'(x)-(R(x)-1)=S(T(x))$, $T(x)\sim2\pi x/\ln^2x$.
The fluctuation of the image is $S$ itself; $S(T)=O(\ln T)$ unconditionally, so
$\pi'(x)=R(x)-1+O(\ln x)$.

**Step 2 (prime powers).** $\Pi'(x)=\sum_k\pi'(x^{1/k})/k$. With $u=\ln x$,
$R(e^u)-1=\sum_m\frac{u^m}{m\,m!\,\zeta(m+1)}$ and $\sum_k\frac1k(u/k)^m=u^m\zeta(m+1)$, so

$$\sum_k\frac{R(x^{1/k})-1}{k}=\sum_m\frac{u^m}{m\,m!}=\mathrm{li}(x)-\ln\ln x-\gamma_E=:\ell(x),\qquad \Pi'(x)=\ell(x)+E(x),$$

$E(x)=\sum_kS(T(x^{1/k}))/k=O(\ln x\,\ln\ln x)$ (for $x^{1/k}<p'_1$ the term is $-(R(x^{1/k})-1)/k=O(u/k^2)$).

**Step 3 (the zeta function).** $d\ell=\frac{e^u-1}{u}du$ and Frullani give
$\int_1^\infty x^{-s}d\ell(x)=\ln\frac{s}{s-1}$. Hence

$$Z'(s)=\prod_n\left(1-p_n'^{-s}\right)^{-1}=\frac{s}{s-1}\,e^{H(s)},\qquad H(s)=s\int_1^\infty E(x)x^{-s-1}dx,$$

and $H$ is analytic in $\Re s>0$ because $E(x)=O(x^{\varepsilon})$. **Theorem (ours, unconditional).**
$Z'$ continues to $\Re s>0$ with one simple pole at $s=1$ and no zero. The image of the primes under
the repaired map has nothing for a second application to use.

Remarks. (i) With $\mathrm{li}$ in place of $R$ (variant L, $p'_n=\mathrm{li}^{-1}(x_n)$) the powers are
not compensated: $\ln Z'_L$ has the terms $-\frac1k\ln(ks-1)$, so $Z'_L$ is zero-free in $\Re s>\tfrac12$
and has an algebraic branch point $(2s-1)^{-1/2}$ at $s=\tfrac12$, and further ones at $1/k$.
(ii) Hilberdink's theorem says a system with $\alpha=0$ must have $\beta\ge\tfrac12$: the regularity
that the primes lost in the integers ($\beta=0$, $\alpha=\tfrac12$ on RH) is exchanged:
$(\alpha,\beta)=(\tfrac12,0)\mapsto(0,\ge\tfrac12)$. (iii) Any rigid point set gives the same result:
only $\#\{x_n\le y\}-y=O(y^{\varepsilon})$ is used. The class is absorbing in the sense that the map
leaves its own domain after one step.

**Computed (R1).** $\sup|S|=1.532$ (at $n=39326$), rms $0.418$, mean $-9\cdot10^{-6}$;
$p'_1=1.817$, $p'_{40000}=479{,}952$; $\sup|S|/\ln p'_{40000}=0.117$.

**Computed (R2).** $T_Y(s)=\sum_{x_n\le Y}p_n'^{-s}-\int_0^Y(R^{-1}(y+1))^{-s}dy$ at
$Y=5000,\ 10^4,\ 2\cdot10^4,\ 39990$:

| $s$ | $T_Y$ at $Y=39990$ | $\lvert T_{39990}-T_{20000}\rvert$ | registered limit $4X^{-\sigma}$ |
|---|---|---|---|
| $0.3$ | $-0.009195$ | $2.7\cdot10^{-8}$ | $0.0992$ |
| $0.3+i$ | $-0.0064-0.0341i$ | $1.4\cdot10^{-7}$ | $0.0992$ |
| $0.3+5i$ | $-0.6714-0.4662i$ | $1.4\cdot10^{-6}$ | $0.0992$ |
| $0.3+14.13i$ | $-1.1030-1.7199i$ | $3.4\cdot10^{-6}$ | $0.0992$ |
| $0.5$ | $-0.015624$ | $4.4\cdot10^{-9}$ | $0.0084$ |
| $0.5+14.13i$ | $-0.8057-1.3834i$ | $2.8\cdot10^{-7}$ | $0.0084$ |

The differences are far below the limit because the registered $Y$ are integers and
$\#\{x_n\le Y\}-Y=0$ at all four: the boundary term vanished (slip 1). At 60 random real
$Y\in(20000,39990)$ the deviation from the limit is $\lvert S(Y)\rvert x^{-\sigma}$ to within
$2.5\cdot10^{-7}$ ($s=0.3$), $1.5\cdot10^{-6}$ ($s=0.3+14.13i$) and $3.5\cdot10^{-8}$ ($s=0.5$); its maximum is $0.0223$ and
$0.00185$. So $T_Y(s)=T_\infty(s)+S(Y)x(Y)^{-s}+$ a remainder of order $10^{-7}$: convergence at the
rate $X^{-\sigma}$, and the integral term is non-resonant as registered.

**Controls (computed).**

| Input | $\sup\lvert\#\{x_n\le y\}-y\rvert$ | $\lvert\Delta(0.3)\rvert$ | $\lvert\Delta(0.5)\rvert$ |
|---|---|---|---|
| zeros (40,000) | 1.53 | $2.7\cdot10^{-8}$ | $4.4\cdot10^{-9}$ |
| lattice $n-\tfrac12$ (C2) | 0.5 | $1.0\cdot10^{-8}$ | $1.6\cdot10^{-9}$ |
| independent uniform points, 20 seeds (C1) | median 179.6 | median 1.40 | median 0.107 |
| zeros (first 1500) | 1.23 | $1.8\cdot10^{-5}$ | $5.2\cdot10^{-6}$ |
| CUE, size 1500, 3 seeds (C3) | 3.02, 2.58, 3.30 | 0.070, 0.014, 0.074 | 0.012, 0.004, 0.013 |
| independent uniform points (1500), 20 seeds | median 29.1 | | |

For independent points the sum behaves like $\sum\pm p^{-\sigma}$: variance
$\int g^2-(\int g)^2/N$ (2.20 and 0.174 predicted, 1.89 and 0.149 measured as rms), growing like
$X^{1/2-\sigma}$: singularities up to $\Re s=\tfrac12$, the random-prime model. For the integers as
log-primes ($a=\ln n$, C4) the unfolded set is the lattice; un-repaired,
$\ln Z=\sum_k(\zeta(ks)-1)/k$ has an essential singularity of $Z$ at $s=1$ (proved by inspection).

**Exploratory (E1).** Beurling integers below $2\cdot10^5$, $E(x)=N'(x)-ax$ with $a$ fitted on
$[2\cdot10^4,2\cdot10^5]$: rms of $E$ on $[2\cdot10^4,6\cdot10^4)$ and $[6\cdot10^4,2\cdot10^5)$:
zeros image 7.9 and 11.3 ($a=0.788$); lattice image 5.8 and 8.5 ($a=0.747$); random image 121 and 80
($a=0.412$); true primes 0. The rigid images have integer errors that grow (local exponent about 0.3
in this range); Hilberdink's $\beta\ge\tfrac12$ is an asymptotic statement and is neither confirmed nor
contradicted here.

## 3. Self-duality

### 3.1 What can be proved

- **One length** $a$: $Z=(1-e^{-as})^{-1}$, poles $2\pi in/a$; the "explicit formula" is Poisson
  summation $\sum_nh(2\pi n/a)=\frac{a}{2\pi}\sum_k\hat h(ka)$. Lengths $a\mathbb N$, spectrum
  $(2\pi/a)\mathbb Z$: self-dual iff $a=\sqrt{2\pi}$ (the circle of that length; the cycle graph).
  **Proved.**
- **Finitely many lengths**: self-dual iff $\{a_j\}$ is invariant under $a\mapsto2\pi/a$; unions of
  lattices only. **Proved.**
- **Curves**: the spectrum is a union of $2g$ shifted lattices; it is one (shifted) lattice iff all
  $\theta_j$ coincide, i.e. the curve is maximal or minimal over $\mathbb F_{q}$, $q$ a square (Hermitian
  curve). Both sides are then lattices. **Proved** (from Weil).
- **Uniformly discrete support and spectrum**: only finite sums of Dirac combs on one lattice
  (Lev-Olevskii). So a self-dual crystalline measure with uniformly discrete support is Poisson
  summation in disguise. **Literature.**
- **Kurasov-Sarnak measures** of rank $n\ge2$: support of linear density, spectrum inside a group of
  rank $n$. Where the support is uniformly discrete (their examples, and Olevskii-Ulanovskii) the
  spectrum is not, by the previous item, so the measure is not self-dual as a set. The general case is
  not settled here. **Literature.**
- **Not uniformly discrete**: Guinand's measure on $\pm\sqrt n$ and the Radchenko-Viazovska pair: both
  sides count $2T^2$. **Literature.**
- **An Euler product with a pole** has $e^x/x$ lengths; its zeros count polynomially (finite
  order). No such system is self-dual. **Proved** (growth).

### 3.2 The trade-off theorem and where the explicit formula sits

**KNS, Theorem 1 (literature, full text).** $\hat f(\xi)=\int f(x)e^{-2\pi i\xi x}dx$. For
$1<p,q<\infty$, $\frac1p+\frac1q=1$, a pair of two-sided sequences $(\Lambda,M)$ is *supercritical* if

$$\limsup_{\lvert j\rvert\to\infty}\lvert\lambda_j\rvert^{p-1}(\lambda_{j+1}-\lambda_j)<\tfrac12,\qquad\limsup_{\lvert j\rvert\to\infty}\lvert\mu_j\rvert^{q-1}(\mu_{j+1}-\mu_j)<\tfrac12,$$

and *subcritical* if both $\liminf$ are $>\tfrac12$. Supercritical pairs are uniqueness pairs for the
Schwartz space ($f\vert_\Lambda=0$, $\hat f\vert_M=0\Rightarrow f=0$); subcritical pairs are not. The
theorem needs power-law gaps on both sides. The explicit-formula pair has exponential gaps on one side
and logarithmic ones on the other ($p=\infty$, $q=1$): **the theorem does not apply.** What applies is
Kulikov's necessary condition (quoted in KNS, section 2.4; abstract of Kulikov 2021): an interpolation
formula with nodes $\Lambda$ for $f$ and $M$ for $\hat f$ requires, for $T,W\ge1$,

$$n_\Lambda(T)+n_M(W)\ge4WT-C\ln^{2+\varepsilon}(4WT),\qquad n_\Lambda(T)=\#(\Lambda\cap[-T,T]).$$

**Normalisation.** In the explicit formula $\sum_\gamma h(\gamma)$ meets
$g(\ln n)=\frac{1}{2\pi}\hat h(\ln n/2\pi)$. So the pair is $M=\{\pm\gamma\}$,
$\Lambda=\{\pm\ln p^k/2\pi\}\cup\{0\}$. BRS use $\Lambda=\{\pm\ln n/4\pi\}$, all integers: the
explicit-formula nodes are the sub-family $n=p^{2k}$.

**The balance (proved, computed).** $D(W)=\inf_{T>0}\left[n_\Lambda(T)+2N(W)-4WT\right]$.
For $\Lambda=\{\pm c\ln n\}$: just below $T=c\ln m$ the count is $2m-3$, and
$\min_m[2m-3-4Wc\ln m]=4Wc(1-\ln 2Wc)-3$. With $2N(W)=\frac W\pi(\ln\frac W{2\pi}-1)+\frac74+2S(W)$:

$$c=\frac1{4\pi}:\quad D(W)=-\frac54+2S(W);\qquad c=\frac1{2\pi}:\quad D(W)=-\frac W\pi\left(\ln\frac{2W}{\pi}-1\right)-\frac54+2S(W).$$

| $W$ | 100 | 300 | 1000 | 3000 | 10000 | 30000 |
|---|---|---|---|---|---|---|
| $D$, integers, $c=1/4\pi$ (K1) | $-1.254$ | $-0.672$ | $-0.482$ | $-0.544$ | $-3.181$ | $-0.517$ |
| $-\tfrac54+2S(W)$ | $-1.255$ | $-0.674$ | $-0.482$ | $-0.545$ | $-3.181$ | $-0.517$ |
| $D$, integers, $c=1/2\pi$ (K2) | $-101.6$ | $-406.7$ | $-1737.2$ | $-6259.9$ | $-24700.1$ | $-84582.2$ |
| $D$, prime powers, $c=1/4\pi$ (K3) | | | $-517$ | $-1804$ | $-6708$ | $-21558$ |
| $D$, prime powers, $c=1/2\pi$ | | | $-2885$ | $-10125$ | $-38742$ | $-129249$ |

(The infimum is taken over all $T>0$; the minimiser is $T=\ln(W/2\pi)/4\pi<1$ in this range, outside
the range $T\ge1$ of Kulikov's statement. The table is the balance of his inequality at every scale, not
a literal application.)

Reading.

1. The BRS pair is **critical**: the $W\ln W$ and $W$ terms cancel identically and the slack is
   $-\frac54+2S(W)$, bounded by $O(\ln W)$. Kulikov's abstract states the close match; the explicit
   constant is ours.
2. In other words (**ours as a formulation**): the main term of Riemann-von Mangoldt is the Legendre
   transform of the counting function of the integers,
   $2\left(N_s(W)-\tfrac78\right)=\sup_x\left[\tfrac W\pi x-2e^x\right]+O(1/W)$.
3. The explicit-formula pair is **far below** the bound: with all integers at its own scale half of
   $4WT$ is missing; with prime powers at the critical scale the deficit is about $(W/\pi)\ln\ln W$
   (measured $-21558$ against $-22279$ at $W=30000$). No interpolation formula of Kulikov's type can
   use only the nodes of the explicit formula. Non-uniqueness (a non-zero $f$ with $f(\gamma)=0$ and
   $\hat f(\ln p^k/2\pi)=0$) is expected: a basis function of BRS attached to a node $\ln n/4\pi$ with
   $n$ not of the form $p^{2k}$ would be one. Not checked against the full text of BRS: **open**.
4. Selberg's pair is **supercritical**: the Weyl term $n_M(W)\sim\frac{\mathrm{Area}}{2\pi}W^2$ alone
   exceeds $4WT$ for $T<\mathrm{Area}\,W/8\pi$, and beyond that the lengths do. Among the classical
   trace formulas zeta with the integers is the critical case (heuristic use of the count).

### 3.3 Where the primes sit (proved)

For critical pairs the counting functions are dual under $n^{\ast}(W)=\sup_T[4WT-n(T)]$. Writing
$n(T)=\varphi(2T)$ turns this into the Legendre transform of $\varphi$, whose only fixed point is
$t^2/2$: **the only self-dual critical growth is $n(T)=2T^2$**, the Radchenko-Viazovska pair. For any
dual pair the local exponents $p=\frac{d\ln n}{d\ln T}$, $q=\frac{d\ln n^{\ast}}{d\ln W}$ at dual points
satisfy $(p-1)(q-1)=1$ (from $n+n^{\ast}=4WT$, $n'=4W$, $n^{\ast\prime}=4T$). For zeta:
$p=\ln\frac W{2\pi}$, $q=1+\frac1{\ln(W/2\pi)-1}$. A distance from self-duality is $p-2=\ln\frac W{2\pi}-2$:
it grows without bound. The primes (with the integers) sit at the end $p\to\infty$, $q\to1$ of the
critical curve; lattices sit below the curve (one formula, no interpolation), Selberg above it.

| System | lengths below $x$ | spectrum below $r$ | against $4WT$ |
|---|---|---|---|
| circle, cycle graph | $x/a$ | $ar/2\pi$ | one Poisson formula; self-dual at $a=\sqrt{2\pi}$ |
| finite union of lattices | linear | linear | self-dual iff closed under $a\mapsto2\pi/a$ |
| Kurasov-Sarnak, rank $n$ | up to $x^n$ | linear | not self-dual |
| graph (Ihara) | $e^x/x$ | linear (periodic) | periodic, finite data |
| curve over $\mathbb F_q$ | $e^x/x$ on $\mathbb N\ln q$ | $2g\,r\ln q/2\pi$ | periodic, finite data |
| Radchenko-Viazovska | $2x^2$ | $2r^2$ | critical, self-dual |
| zeta, integers at $\ln n/4\pi$ | $2e^{4\pi x}$ | $\frac r\pi\ln\frac r{2\pi e}$ | critical, slack $-\frac54+2S$ |
| zeta, prime powers (explicit formula) | $e^x/x$ | $\frac r\pi\ln\frac r{2\pi e}$ | subcritical by half |
| Selberg | $e^x/x$ | $\frac{\mathrm{Area}}{4\pi}r^2$ | supercritical |
| repaired image of the zeros | $e^x/x$ | none in $\Re s>0$ | outside the domain |

## 4. Classical and ours

Classical: the duality and its involutive character (Guinand, Weil, Landau, Cramér); crystalline
measures and their classification; the secondary zeta function and its constants (Voros); the
thresholds (KNS, Kulikov) and the critical pairs (RV, BRS); Hilberdink's trade-off.

Ours: (a) the obstruction to iteration in three forms (dense singularities of the Euler product over
the zeros with the constants $c(a/b,p)$; the finite model ending at Dedekind eta; growth mismatch);
(b) the theorem $Z'(s)=\frac{s}{s-1}e^{H(s)}$ for the density-matched image, with the fluctuation
identified as $S(T)$ and the need for $R$ instead of $\mathrm{li}$; (c) the small-$s$ expansion of the
Euler product over the zeros from Voros' data; (d) the slack $-\frac54+2S(W)$, the Legendre formulation
and the conjugate local exponents. Honest size: an obstruction and a placement, no new law of the primes.

## 5. Rule outcomes and slips

| Rule | Outcome |
|---|---|
| R1 rigidity | pass: sup 1.532, rms 0.418 |
| R2 convergence | pass, degenerately (slip 1); the real-$Y$ addition shows the rate $X^{-\sigma}$ |
| C1 independent points | pass: medians 1.40 and 0.107, sup 179.6 |
| C2 lattice | pass |
| C3 CUE | pass: sup at most 3.30, differences within $8X^{-\sigma}$ |
| C4 integers | derivation only |
| R3 additive dual | pass: all 11 within 0.0033 |
| R4 Euler product near 0 | pass: drifts 0.0007 and 0.0014; constant 0.405900 against Voros 0.405909 |
| K1, K2 | pass: within 0.0015 and 0.003 |
| K3 | pass |

Slips.

1. R2 used integer $Y$, where the count of unfolded zeros equals $Y$ exactly (at all four values), so
   the boundary term $S(Y)X^{-\sigma}$ was zero and the test was much easier than intended. Repaired
   after the run with 60 real $Y$ (not a registered rule).
2. C1 quoted the standard deviations of a Poisson process (3.1, 0.244); the control draws a fixed
   number of points, for which the values are 2.20 and 0.174. The rule thresholds were met either way.
3. The registration says the balance is "computed over all $T>0$" and the minimiser lies at $T<1$,
   below the range of Kulikov's statement; the note says so, the registration only in passing.

Also post-registration: the three residues of section 2.2, the $\sigma$-dependence in 2.1, and the
comparison with Voros' constant (found after the run).

## 6. Lesson

The zero-prime duality has two layers. The linear layer (Fourier) is an involution and cannot be
iterated into anything new. The nonlinear layer (Euler product, then zeros) has a domain so thin that
its image never lands back in it: the obstacle is growth, and it is quantified by the Legendre duality
of the counting functions. Assumptions that could be broken next: (i) "lengths are the zeros
themselves": use instead the BRS dual sequence, which is built to be critical; (ii) "one zeta": iterate
on the pair (zeta, interpolation kernel) of BRS, where the functional equation of the kernel is the
duality; (iii) non-uniqueness for the explicit-formula nodes should be settled from the full text of
BRS.

## 7. Validation

`r207_check.py` recomputes with other code paths: $N_s$ from the Stirling expansion; $R$ from the
Möbius sum on a grid, checked against `mpmath.riemannr`; $T_Y$ by quadrature in $u=\ln x$ (12 values,
agreement $<2\cdot10^{-5}$); $F$ and $\ln Z_A$ in mpmath; the balance by explicit counting with primes
from sympy; the residues $c(a/b,p)$; Voros' constant. Result: all checks ok.
