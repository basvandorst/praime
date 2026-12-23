# Round 222: the first correction to the independence of the zeros of two L-functions (23 Dec 2026)

**In short.** Zeros of two different primitive $L$-functions are believed independent at the scale of the mean spacing, while round 217 found
their amplitudes correlated ($\kappa$ of order 0.3 to 0.5).
1. The counting fluctuations are correlated at order one: $\mathrm{cov}(S_a(t),S_b(t+D))=\kappa/\pi^2$, with $\kappa$ the prime sum of round 217.
2. The zeros deviate from independence at relative order $1/\ln^2T$: the cross cluster function is $\tfrac1{2\pi^2}\mathrm{Re}\,D_\psi(1+ir)$,
   $D_\psi(s)=\sum\Lambda(n)^2\psi(n)n^{-s}$, $\psi=\chi_a\bar\chi_b$, plus, for equal moduli, an oscillating term $W_a\bar W_b\,|L(1+ir,\psi)|^2A_\psi(ir)$.
3. Registered test on 56 objects and 8 controls (zeros of $\zeta$ to 33180 and of 16 characters mod 5, 7, 13): slope of measured on predicted
   covariance $0.9996\pm0.0009$; pair counts follow the cluster function (16 pairs, slopes 0.969 to 1.064); the oscillating term has slope
   $0.994\pm0.047$. Twelve of thirteen rules pass; R4 (a 3 % Kolmogorov bound on independence) fails on 7 of 76 replicas, where the predicted term is largest.

Registration: [round222.txt](../../../data/study/preregister/round222.txt) (commit 43f1035d, before any statistic between two zero lists).
Code: [r222.py](../r222.py), independent check [r222_check.py](../r222_check.py); it reuses the grid code of [r217.py](../r217.py).
Data: [r222_theory.json](../../../data/study/r222_theory.json), [r222_validate.json](../../../data/study/r222_validate.json),
[r222_run.json](../../../data/study/r222_run.json).
Earlier: [AMPLITUDE_23DEC.md](AMPLITUDE_23DEC.md) (round 217), [ASYMMETRY_22DEC.md](ASYMMETRY_22DEC.md) (round 214).
No literature search was made in this round; statements about the literature are from memory and not verified.

## 1. Conventions

$\chi^{(q)}_k$: the character mod $q$ with $\chi(g^j)=e^{2\pi ijk/(q-1)}$, $g=2,3,2$ for $q=5,7,13$; $\bar\chi_k=\chi_{q-1-k}$; parity $a=k\bmod2$; $\zeta$ is modulus 1.
$\vartheta_c(t)=\tfrac t2\ln\tfrac q\pi+\mathrm{Im}\ln\Gamma(\tfrac14+\tfrac a2+\tfrac{it}2)$, $\ell_c=\vartheta_c'$, smooth density of zeros $\bar d_c=\ell_c/\pi$.
$W=\tau(\chi)/(i^a\sqrt q)$; $Z=W^{-1/2}e^{i\vartheta}L(\tfrac12+it,\chi)$ is real.
$S_c(t)=\tfrac1\pi\arg L(\tfrac12+it,\chi)$, the argument continued along the horizontal line from $+\infty+it$;
$S_c(t)=N_c(t)-\vartheta_c(t)/\pi+s_0$ with $N_c(t)$ the number of zeros with $0<\gamma\le t$, $s_0=-1$ for $\zeta$ and $s_0=\tfrac1\pi\mathrm{Arg}\,L(\tfrac12,\chi)$ otherwise.
$\psi=\chi_a\bar\chi_b$ ($\bar\chi_b$ for $a=\zeta$; the principal character for $a=b$). Lag $r=\gamma_a-\gamma_b$; unfolded lag $x=(\vartheta_a(\gamma_a)-\vartheta_a(\gamma_b))/\pi$.
An object $(a,b,D)$ compares $S_a(t)$ with $S_b(t+D)$, and the zeros of $a$ with the zeros of $b$ moved to $\gamma_b-D$.

Zero lists: $\zeta$ from `zeros_40000_flint.txt` below 33180; characters from the stored grids (step 0.025), zeros = sign changes of $Z$ refined by bisection on the
four-point Lagrange interpolant, plus a search for two zeros in one grid cell (none found). Zeros below the top: 39986, 9878, 6068, 6120 for $\zeta$, $\chi^{(5)}_1$, $\chi^{(7)}_1$, $\chi^{(13)}_1$.

## 2. Derivation

**Step 1 (explicit formula; classical).** With $\varepsilon\to0^+$,

$$d_a(t)=\sum_{\gamma_a}\delta(t-\gamma_a)=\bar d_a(t)+\frac1\pi\mathrm{Re}\,\frac{L'}{L}\big(\tfrac12+\varepsilon+it,\chi_a\big),\qquad
\frac1\pi\mathrm{Re}\,\frac{L'}{L}=-\frac1\pi\mathrm{Re}\sum_n\frac{\Lambda(n)\chi_a(n)}{n^{1/2+it}},\qquad S_a'=d_a-\bar d_a .$$

**Step 2 (diagonal terms; heuristic, the method of Bogomolny and Keating).** Averaging over $t$ keeps $n=m$:

$$\big\langle (d_a-\bar d_a)(t+r)\,(d_b-\bar d_b)(t)\big\rangle_{\rm diag}=\frac1{2\pi^2}\mathrm{Re}\,D_\psi(1+ir),\qquad
D_\psi(s)=\sum_n\frac{\Lambda(n)^2\psi(n)}{n^s}=(\ln L)''(s,\psi)-\sum_p\frac{\ln^2p\;z^2}{(1-z)^2},\quad z=\frac{\psi(p)}{p^s}.$$

For $\psi$ principal, $D_\psi(1+ir)\sim-1/r^2$: the usual repulsion. For $\psi$ non-principal $L(s,\psi)$ is regular at $s=1$ and $D_\psi(1)$ is a finite complex number:
the zeros of two different $L$-functions neither repel nor attract at leading order, and the first correction is

$$R_{ab}(x)-1=\frac{\pi^2C_{ab}}{\ell_a\ell_b}\approx\frac{\mathrm{Re}\,D_\psi(1)}{2\ell_a\ell_b}=O\Big(\frac1{\ln^2T}\Big),$$

attraction if $\mathrm{Re}\,D_\psi(1)>0$, repulsion if it is negative. Examples: $D_\psi(1)=-1.576$ for $\chi^{(5)}_1,\chi^{(5)}_3$ ($\psi=(\cdot/5)$), $0.013-0.031i$ for $\zeta,\chi^{(5)}_1$, $-1.60+0.00i$ (to 0.004) for $\chi^{(13)}_1,\chi^{(13)}_7$.

**Step 3 (the swap term; heuristic, ratios recipe of Conrey, Farmer, Zirnbauer and of Conrey, Snaith, here for two characters).**
In $\langle L(\tfrac12+\alpha+it,\chi_a)L(\tfrac12+\beta-it,\bar\chi_b)/[L(\tfrac12+\gamma+it,\chi_a)L(\tfrac12+\delta-it,\bar\chi_b)]\rangle$ replace each numerator by the two halves of its
approximate functional equation, $L(s,\chi)=\sum\chi(n)n^{-s}+X_\chi(s)\sum\bar\chi(n)n^{s-1}$, $X_\chi(\tfrac12+it)=We^{-2i\vartheta(t)}$, and keep products without a fast phase.
The product of the two second halves carries $X_a(\tfrac12+\alpha+it)X_{\bar b}(\tfrac12+\beta-it)=W_a\bar W_be^{-2i(\vartheta_a-\vartheta_b)}(qt/2\pi)^{-(\alpha+\beta)}$ when the moduli are equal;
for coprime moduli the phase $(q_b/q_a)^{it}$ forces $nq_b=mq_a$, where $\bar\chi_a(n)=0$: no such term. The Euler product of the diagonal of the swapped sum is

$$\frac{L(1-\alpha-\beta,\bar\psi)\,L(1+\gamma+\delta,\psi)}{\zeta(1-\alpha+\gamma)\,\zeta(1-\beta+\delta)}\,A',\qquad\text{local factor at }p\nmid q:\ \frac{1+w-2/p}{1-\tilde w},\quad w=\frac{\psi(p)}{p^{1+\gamma+\delta}},\ \tilde w=\frac{\bar\psi(p)}{p^{1-\alpha-\beta}}$$

(four cases of $m+k=n+h$ with $h,k\in\{0,1\}$: $1/(1-uv)$, $u'v'/(1-uv)$, $-uu'/(1-uv)$, $-vv'/(1-uv)$, $uu'=vv'=1/p$ at $\gamma=\alpha$, $\delta=\beta$).
Differentiating in $\alpha$ and $\beta$ at $\gamma=\alpha$, $\delta=\beta$, $\alpha+\beta=ir$ (the two zeta factors vanish to first order) gives, for $q_a=q_b=q$,

$$C_{ab}(r;t)=\frac1{2\pi^2}\mathrm{Re}\Big[D_\psi(1+ir)+E_{ab}(t)\,e^{-2i(\vartheta_a(t+r)-\vartheta_a(t))}\,|L(1+ir,\psi)|^2A_\psi(ir)\Big],$$

$$E_{ab}(t)=W_a\bar W_b\,e^{-2i(\vartheta_a(t)-\vartheta_b(t))},\qquad
A_\psi(ir)=\prod_{p\mid q}\Big(1-\frac1p\Big)^{-2}\prod_{p\nmid q}\frac{(1-w)(1+w-2/p)}{(1-1/p)^2},\quad w=\frac{\psi(p)}{p^{1+ir}} .$$

In unfolded units the second term is $E_{ab}e^{-2\pi ix}|L|^2A/(2\ell^2)$: an oscillation with the period of one mean spacing whose phase is fixed by the two root numbers
(and by $e^{\mp i\pi/2}$ when the parities differ, since $\vartheta_a-\vartheta_b\to\pm\pi/4$). For $a=b=\zeta$ the formula is the known one
($D\to(\zeta'/\zeta)'-B$, $A$ the Conrey-Snaith product), and near $r=0$ it gives $-\sin^2(\ell r)/(\pi r)^2$.
Two remarks (computed): $A_\psi(0)=0$ whenever $\psi(3)=-1$ (the factor $1+w-2/p$ at $p=3$), so the mod-5 conjugate pair has no oscillating term at $r=0$
($|L(1,\psi)|^2A_\psi(0)$ = 1.0e-14 there, against -0.958 for $\chi^{(13)}_1,\chi^{(13)}_7$ and 0.937 for $\chi^{(13)}_1,\chi^{(13)}_3$);
and a Gaussian-process model of $Z_a,Z_b$ with the measured cross moment gives another phase, $E_{ab}\overline{L(1+ir,\psi)}^2$ instead of $E_{ab}|L|^2$ (alternative H2, registered).

**Step 4 (counting functions; derived from steps 2 and 3).** Since $S'=d-\bar d$, $K(D)=\mathrm{cov}(S_a(t),S_b(t+D))$ satisfies $-K''(-r)=C_{ab}(r)$, so

$$\mathrm{cov}\big(S_a(t),S_b(t+D)\big)=\frac{\kappa}{\pi^2}+K_{\rm osc},\qquad
\kappa=\frac12\mathrm{Re}\sum_p\sum_{k\ge1}\frac{(\psi(p)p^{iD})^k}{k^2p^k}=\frac12\mathrm{Re}\Big[\ln L(1-iD,\psi)-\sum_p\sum_{k\ge2}\Big(\frac1k-\frac1{k^2}\Big)\frac{(\psi(p)p^{iD})^k}{p^k}\Big],$$

$$K_{\rm osc}=\frac{\mathrm{Re}\,E_{ab}}{8\pi^2\ell_a\ell_b}\,|L(1,\psi)|^2A_\psi(0)\quad(D=0,\ q_a=q_b;\ \text{at most }0.0013\text{ here}),$$

and $K_{\rm osc}=0$ otherwise (for $|D|\ge25$ its phase $(qt/2\pi)^{-iD}$ averages out). The same $\kappa/\pi^2$ follows in one line from $S=\tfrac1\pi\mathrm{Im}\ln L$ and independent
phases $U_p=p^{-it}$: $\mathrm{cov}(\mathrm{Im}\,aU^k,\mathrm{Im}\,bU^k)=\tfrac12\mathrm{Re}\,a\bar b$, the same number as for the real parts (round 217).
The variance of $S$ is 0.165 to 0.175 on these lists, so the correlation coefficient reaches $\pm0.33$.

**Step 5 (mirror rule; derived).** The zeros of $\bar\chi$ are the negatives of the zeros of $\chi$, and $(\psi,D)\to(\bar\psi,-D)$ leaves $\kappa$ and $\mathrm{Re}\,D_\psi$ unchanged:
$(a,b,D)$ and $(\bar a,\bar b,-D)$ are two replicas with independent data, with $x\to-x$ (so $V\to\bar V$). The oscillating terms of the two replicas differ when the
parities differ ($E_{\bar a\bar b}=\overline{W_a\bar W_b}e^{-2i(\vartheta_a-\vartheta_b)}$), so the oscillating term is tested replica by replica.

## 3. Statistics (as registered)

- $S$-covariance on $t=lo,lo+0.05,\ldots$; block bootstrap with blocks of height 100.
- Short distance: per zero of $b$, $n$ = number of zeros of $a$ with $|x|\le1$ and $v=\sum e^{2\pi ix}$; $U=\langle n\rangle-2$, $V=\langle v\rangle$;
  predicted $U=\langle\int_{-1}^1(R-1)dx\rangle$, $V=\langle\int_{-1}^1(R-1)e^{2\pi ix}dx\rangle$.
- Lag-resolved: counts of $r=\gamma_a-\gamma_b$ in 40 bins of width 1 on $[-20,20]$ against the smooth expectation, $y=\text{count}/E_0-1$.
- Nearest neighbour: $u$ = unfolded distance from a zero of $b$ to the nearest zero of $a$; under independence $P(u>x)=\sum_n\max(s_n-2x,0)/\sum_ns_n$ from the gaps $s_n$ of $a$.
- $(\ln L)''$ for non-principal $\psi$ by a central second difference in $s$ with step $10^{-3}$; prime sums over $p\le30000$ ($D_\psi$, $A_\psi$) and $p\le10^5$ ($\kappa$).

## 4. Results

### 4.1 Covariance of the counting functions (R1): predicted $\kappa/\pi^2+K_{\rm osc}$ against measured

| object | replicas | $\kappa$ | predicted | measured | SE | $z$ | correlation coefficient |
|---|---|---|---|---|---|---|---|
| $\zeta$ $\times$ $\chi^{(5)}_{1}$ | 2 | $-0.0176$ | $-0.00179$ | $-0.00176$ | 0.00028 | $+0.1$ | $-0.011$ |
| $\zeta$ $\times$ $\chi^{(5)}_{1}$ $D$ = 55.9 | 2 | $+0.4863$ | $+0.04927$ | $+0.04939$ | 0.00034 | $+0.3$ | $+0.300$ |
| $\zeta$ $\times$ $\chi^{(5)}_{1}$ $D$ = -55.9 | 2 | $-0.5395$ | $-0.05467$ | $-0.05462$ | 0.00029 | $+0.2$ | $-0.332$ |
| $\zeta$ $\times$ $\chi^{(7)}_{1}$ | 2 | $-0.0339$ | $-0.00344$ | $-0.00328$ | 0.00039 | $+0.4$ | $-0.020$ |
| $\zeta$ $\times$ $\chi^{(7)}_{2}$ | 2 | $-0.2905$ | $-0.02943$ | $-0.02946$ | 0.00035 | $-0.1$ | $-0.180$ |
| $\zeta$ $\times$ $\chi^{(13)}_{1}$ | 2 | $+0.1684$ | $+0.01706$ | $+0.01711$ | 0.00032 | $+0.2$ | $+0.103$ |
| $\zeta$ $\times$ $\chi^{(13)}_{2}$ | 2 | $-0.0529$ | $-0.00536$ | $-0.00550$ | 0.00039 | $-0.4$ | $-0.033$ |
| $\zeta$ $\times$ $\chi^{(13)}_{3}$ | 2 | $+0.1193$ | $+0.01209$ | $+0.01243$ | 0.00033 | $+1.0$ | $+0.075$ |
| $\zeta$ $\times$ $\chi^{(13)}_{4}$ | 2 | $-0.2125$ | $-0.02153$ | $-0.02146$ | 0.00033 | $+0.2$ | $-0.129$ |
| $\zeta$ $\times$ $\chi^{(13)}_{5}$ | 2 | $-0.2634$ | $-0.02669$ | $-0.02677$ | 0.00038 | $-0.2$ | $-0.161$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(5)}_{3}$ | 1 | $-0.4598$ | $-0.04659$ | $-0.04656$ | 0.00039 | $+0.1$ | $-0.282$ |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{2}$ | 2 | $-0.0339$ | $-0.00344$ | $-0.00356$ | 0.00037 | $-0.3$ | $-0.021$ |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{4}$ | 2 | $+0.0117$ | $+0.00118$ | $+0.00131$ | 0.00030 | $+0.4$ | $+0.008$ |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{5}$ | 1 | $-0.2905$ | $-0.02969$ | $-0.02953$ | 0.00057 | $+0.3$ | $-0.176$ |
| $\chi^{(7)}_{2}$ $\times$ $\chi^{(7)}_{4}$ | 1 | $-0.2905$ | $-0.02922$ | $-0.02897$ | 0.00050 | $+0.5$ | $-0.173$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{2}$ | 2 | $+0.1684$ | $+0.01706$ | $+0.01725$ | 0.00038 | $+0.5$ | $+0.099$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{3}$ | 2 | $-0.0529$ | $-0.00463$ | $-0.00499$ | 0.00035 | $-1.0$ | $-0.029$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{4}$ | 2 | $+0.1193$ | $+0.01209$ | $+0.01184$ | 0.00036 | $-0.7$ | $+0.068$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{5}$ | 2 | $-0.2125$ | $-0.02092$ | $-0.02102$ | 0.00037 | $-0.3$ | $-0.120$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{7}$ | 2 | $-0.2563$ | $-0.02661$ | $-0.02664$ | 0.00032 | $-0.1$ | $-0.152$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{8}$ | 2 | $-0.2634$ | $-0.02669$ | $-0.02675$ | 0.00038 | $-0.2$ | $-0.153$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{9}$ | 2 | $-0.2125$ | $-0.02107$ | $-0.02162$ | 0.00039 | $-1.4$ | $-0.124$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{10}$ | 2 | $+0.1193$ | $+0.01209$ | $+0.01197$ | 0.00036 | $-0.3$ | $+0.069$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{11}$ | 1 | $-0.0529$ | $-0.00570$ | $-0.00539$ | 0.00062 | $+0.5$ | $-0.031$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{3}$ | 2 | $+0.1684$ | $+0.01706$ | $+0.01692$ | 0.00035 | $-0.4$ | $+0.097$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{4}$ | 2 | $-0.0529$ | $-0.00482$ | $-0.00495$ | 0.00034 | $-0.4$ | $-0.028$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{5}$ | 2 | $+0.1193$ | $+0.01209$ | $+0.01192$ | 0.00030 | $-0.6$ | $+0.068$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{7}$ | 2 | $-0.2634$ | $-0.02669$ | $-0.02693$ | 0.00038 | $-0.6$ | $-0.154$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{8}$ | 2 | $-0.2563$ | $-0.02576$ | $-0.02572$ | 0.00039 | $+0.1$ | $-0.147$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{9}$ | 2 | $-0.2634$ | $-0.02669$ | $-0.02694$ | 0.00039 | $-0.7$ | $-0.154$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{10}$ | 1 | $-0.2125$ | $-0.02187$ | $-0.02206$ | 0.00054 | $-0.4$ | $-0.126$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{4}$ | 2 | $+0.1684$ | $+0.01706$ | $+0.01692$ | 0.00035 | $-0.4$ | $+0.097$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{5}$ | 2 | $-0.0529$ | $-0.00608$ | $-0.00580$ | 0.00043 | $+0.6$ | $-0.033$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{7}$ | 2 | $-0.2125$ | $-0.02219$ | $-0.02193$ | 0.00045 | $+0.6$ | $-0.126$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{8}$ | 2 | $-0.2634$ | $-0.02669$ | $-0.02661$ | 0.00031 | $+0.3$ | $-0.152$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{9}$ | 1 | $-0.2563$ | $-0.02533$ | $-0.02579$ | 0.00050 | $-0.9$ | $-0.148$ |
| $\chi^{(13)}_{4}$ $\times$ $\chi^{(13)}_{5}$ | 2 | $+0.1684$ | $+0.01706$ | $+0.01703$ | 0.00034 | $-0.1$ | $+0.098$ |
| $\chi^{(13)}_{4}$ $\times$ $\chi^{(13)}_{7}$ | 2 | $+0.1193$ | $+0.01209$ | $+0.01209$ | 0.00042 | $-0.0$ | $+0.069$ |
| $\chi^{(13)}_{4}$ $\times$ $\chi^{(13)}_{8}$ | 1 | $-0.2125$ | $-0.02092$ | $-0.02110$ | 0.00056 | $-0.3$ | $-0.121$ |
| $\chi^{(13)}_{5}$ $\times$ $\chi^{(13)}_{7}$ | 1 | $-0.0529$ | $-0.00610$ | $-0.00590$ | 0.00063 | $+0.3$ | $-0.034$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ | 2 | $+0.0593$ | $+0.00600$ | $+0.00613$ | 0.00036 | $+0.4$ | $+0.037$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{5}$ | 2 | $-0.1077$ | $-0.01091$ | $-0.01060$ | 0.00037 | $+0.8$ | $-0.064$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{2}$ | 2 | $-0.3189$ | $-0.03231$ | $-0.03233$ | 0.00035 | $-0.1$ | $-0.196$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{4}$ | 2 | $+0.3453$ | $+0.03499$ | $+0.03498$ | 0.00042 | $-0.0$ | $+0.212$ |
| $\chi^{(5)}_{1}$ shift 231.4 | 2 | $-0.5031$ | $-0.05098$ | $-0.05116$ | 0.00029 | $-0.6$ | $-0.309$ |
| $\chi^{(5)}_{1}$ shift 326.1 | 2 | $+0.5321$ | $+0.05391$ | $+0.05376$ | 0.00028 | $-0.5$ | $+0.325$ |
| $\chi^{(5)}_{1}$ shift 245.4 | 2 | $+0.4446$ | $+0.04504$ | $+0.04523$ | 0.00031 | $+0.6$ | $+0.273$ |
| $\chi^{(5)}_{1}$ shift 105.2 | 2 | $-0.4155$ | $-0.04210$ | $-0.04204$ | 0.00031 | $+0.2$ | $-0.254$ |
| $\chi^{(5)}_{1}$ shift 120.0 | 2 | $+0.2732$ | $+0.02768$ | $+0.02777$ | 0.00034 | $+0.3$ | $+0.168$ |
| $\chi^{(5)}_{1}$ shift 158.2 | 2 | $-0.2442$ | $-0.02475$ | $-0.02486$ | 0.00031 | $-0.4$ | $-0.150$ |
| $\chi^{(7)}_{1}$ shift 217.8 | 2 | $+0.5221$ | $+0.05290$ | $+0.05294$ | 0.00042 | $+0.1$ | $+0.315$ |
| $\chi^{(7)}_{1}$ shift 231.8 | 2 | $-0.5423$ | $-0.05495$ | $-0.05458$ | 0.00040 | $+0.9$ | $-0.325$ |
| $\chi^{(13)}_{1}$ shift 185.5 | 2 | $-0.5645$ | $-0.05720$ | $-0.05711$ | 0.00042 | $+0.2$ | $-0.327$ |
| $\chi^{(13)}_{1}$ shift 280.7 | 2 | $+0.5595$ | $+0.05669$ | $+0.05646$ | 0.00036 | $-0.6$ | $+0.323$ |
| $\zeta$ shift 280.8 | 1 | $+0.5281$ | $+0.05351$ | $+0.05330$ | 0.00034 | $-0.6$ | $+0.306$ |
| $\zeta$ shift 185.4 | 1 | $-0.5722$ | $-0.05798$ | $-0.05791$ | 0.00021 | $+0.3$ | $-0.333$ |
| control $\chi^{(5)}_{1}$ shift 53.2 | 2 | $-0.0003$ | $-0.00003$ | $-0.00007$ | 0.00029 | $-0.1$ | $-0.000$ |
| control $\chi^{(5)}_{1}$ shift 273.4 | 2 | $+0.0007$ | $+0.00007$ | $+0.00023$ | 0.00031 | $+0.5$ | $+0.001$ |
| control $\chi^{(5)}_{1}$ shift 292.7 | 2 | $-0.0013$ | $-0.00013$ | $-0.00010$ | 0.00030 | $+0.1$ | $-0.001$ |
| control $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 29.9 | 2 | $+0.0009$ | $+0.00009$ | $-0.00007$ | 0.00038 | $-0.4$ | $-0.000$ |
| control $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 120.0 | 2 | $-0.0003$ | $-0.00003$ | $-0.00000$ | 0.00037 | $+0.1$ | $-0.000$ |
| control $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 284.0 | 2 | $-0.0000$ | $-0.00000$ | $+0.00003$ | 0.00037 | $+0.1$ | $+0.000$ |
| control $\zeta$ shift 129.0 | 1 | $-0.0013$ | $-0.00013$ | $+0.00005$ | 0.00021 | $+0.8$ | $+0.000$ |
| control $\zeta$ shift 242.2 | 1 | $+0.0004$ | $+0.00004$ | $+0.00012$ | 0.00020 | $+0.4$ | $+0.001$ |

Fit over the 56 objects that are not controls: slope $0.9996\pm0.0009$, intercept $-0.00001\pm0.00003$, correlation 0.99998;
rms of measured minus predicted 0.00019 against rms of the measured values 0.0306; 56 of 56 within the tolerance; sign correct in 39 of 39 objects with
$|\text{predicted}|\ge0.015$. Bootstrap errors 0.00020 to 0.00063; the rms $z$ is 0.50, so the block bootstrap overstates the error by about a factor 2.
Variance of $S$: 0.159 to 0.176; correlation coefficients from $-0.333$ to $+0.325$.

### 4.2 Zeros at short distance (R2a to R2c): $U$ for the 42 objects with $D=0$

Slope of $U$ on predicted $U$: $0.945\pm0.054$, intercept $-0.0014\pm0.0013$, correlation 0.940; 38 of 42 within $\max(3\,\mathrm{SE},0.01)$; median SE 0.0034.
The rms $z$ about the prediction is 1.73, about zero (independence) 6.67: the deviation from independence is detected, and the residual is 1.7 bootstrap errors.
Objects with $|U_{\rm pred}|\ge0.03$ (sign correct in 9 of 9):

| object | $U$ predicted | $U$ measured | SE | $z$ |
|---|---|---|---|---|
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(5)}_{3}$ | $-0.0514$ | $-0.0479$ | 0.0040 | $+0.9$ |
| $\zeta$ $\times$ $\chi^{(13)}_{5}$ | $-0.0459$ | $-0.0424$ | 0.0030 | $+1.1$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{2}$ | $-0.0399$ | $-0.0433$ | 0.0031 | $-1.1$ |
| $\zeta$ $\times$ $\chi^{(7)}_{2}$ | $-0.0379$ | $-0.0347$ | 0.0032 | $+1.0$ |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{7}$ | $-0.0364$ | $-0.0462$ | 0.0035 | $-2.8$ |
| $\chi^{(7)}_{2}$ $\times$ $\chi^{(7)}_{4}$ | $-0.0358$ | $-0.0331$ | 0.0049 | $+0.5$ |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{8}$ | $-0.0357$ | $-0.0342$ | 0.0034 | $+0.5$ |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{9}$ | $-0.0354$ | $-0.0289$ | 0.0059 | $+1.1$ |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{5}$ | $-0.0324$ | $-0.0352$ | 0.0041 | $-0.7$ |

All nine are repulsions: $U$ is the excess of pairs per zero in a window that holds 2 for independent lists, so the deficit is 1.5 to 2.5 %. At lag zero no object of this set has a
predicted attraction above 0.03; attraction appears at shifts (objects with $D\ne0$ in r222_run.json, up to $+0.09$, measured $+0.089$ for $\chi^{(5)}_1$ shifted by 326.1).

### 4.3 The oscillating term (R2d, R2e)

Registered projection over the 52 replicas of the same-modulus objects, $b=\sum\mathrm{Re}(V\bar V_{\rm pred})/\sum|V_{\rm pred}|^2$: $b=0.995\pm0.046$, quadrature $+0.063$;
phase within $90^\circ$ of the prediction in 35 of 37 replicas with $|V_{\rm pred}|\ge0.02$; rms $|V_{\rm pred}|$ 0.0341. Alternative H2: $b=0.186$.
Not registered (the registered $V_{\rm pred}$ contains the diagonal part too): the oscillating part alone, $V-V_{\rm diag}$ on $V_{\rm pred}-V_{\rm diag}$:
$b=0.994\pm0.047$, quadrature $+0.026$, H2 $0.133$; phase correct in 32 of 33; rms of the predicted oscillating part 0.0331.
So the swap term is there with the predicted size and the phase $W_a\bar W_b$, and the Gaussian-model phase is excluded.
Objects without a swap term ($\zeta$ against a character, mod 5 against mod 7; 24 components of $V-V_{\rm pred}$): rms $z$ 0.67, mean $-0.18$, none beyond 3.

### 4.4 Lag-resolved pair counts (R2f) and shifted objects (R2g)

| pair | zeros of $b$ | slope | intercept | correlation | rms predicted | rms residual |
|---|---|---|---|---|---|---|
| $\zeta$ $\times$ $\chi^{(5)}_{1}$ | 9762 | $1.018\pm0.026$ | $-0.0000$ | 0.996 | 0.0310 | 0.0027 |
| $\zeta$ $\times$ $\chi^{(5)}_{3}$ | 9764 | $0.997\pm0.022$ | $+0.0001$ | 0.996 | 0.0310 | 0.0027 |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(5)}_{3}$ | 9764 | $1.006\pm0.021$ | $+0.0002$ | 0.994 | 0.0258 | 0.0029 |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ | 5946 | $1.047\pm0.033$ | $-0.0002$ | 0.989 | 0.0253 | 0.0040 |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{2}$ | 5947 | $1.036\pm0.030$ | $+0.0001$ | 0.996 | 0.0319 | 0.0033 |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{4}$ | 5948 | $1.013\pm0.028$ | $+0.0002$ | 0.989 | 0.0279 | 0.0042 |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{5}$ | 5948 | $1.064\pm0.033$ | $+0.0004$ | 0.993 | 0.0262 | 0.0037 |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{5}$ | 5948 | $0.979\pm0.032$ | $+0.0000$ | 0.992 | 0.0246 | 0.0032 |
| $\chi^{(7)}_{2}$ $\times$ $\chi^{(7)}_{4}$ | 5948 | $0.978\pm0.027$ | $+0.0002$ | 0.990 | 0.0245 | 0.0035 |
| $\chi^{(7)}_{1}$ $\times$ $\chi^{(7)}_{2}$ | 5947 | $0.978\pm0.025$ | $+0.0001$ | 0.988 | 0.0271 | 0.0042 |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{11}$ | 5986 | $1.026\pm0.030$ | $-0.0000$ | 0.988 | 0.0238 | 0.0038 |
| $\chi^{(13)}_{3}$ $\times$ $\chi^{(13)}_{9}$ | 5987 | $0.973\pm0.036$ | $+0.0002$ | 0.991 | 0.0241 | 0.0033 |
| $\chi^{(13)}_{2}$ $\times$ $\chi^{(13)}_{10}$ | 5987 | $0.974\pm0.032$ | $+0.0001$ | 0.990 | 0.0259 | 0.0037 |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{2}$ | 5985 | $1.049\pm0.027$ | $-0.0001$ | 0.991 | 0.0250 | 0.0037 |
| $\chi^{(13)}_{1}$ $\times$ $\chi^{(13)}_{3}$ | 5986 | $0.969\pm0.032$ | $-0.0000$ | 0.994 | 0.0236 | 0.0026 |
| $\zeta$ $\times$ $\chi^{(13)}_{1}$ | 5986 | $0.976\pm0.023$ | $+0.0001$ | 0.992 | 0.0358 | 0.0045 |

Mean slope $1.005\pm0.008$, median correlation 0.992. The pair density of two different zero lists at lags up to 20 follows $\tfrac1{2\pi^2}\mathrm{Re}\,D_\psi(1+ir)$
(plus the swap term), with excursions of $\pm5$ % set by the primes through $\psi(p)p^{-ir}$.
The 22 objects with $D\ne0$ (shifted copies, shifted pairs, controls): slope of $U$ on predicted $U$ $0.995\pm0.007$, intercept $+0.0002\pm0.0004$, correlation 0.9995.

### 4.5 Controls (R3)

| control | $\kappa$ | cov measured | SE | $U$ predicted | $U$ measured | SE | $V$ predicted | $V$ measured |
|---|---|---|---|---|---|---|---|---|
| $\chi^{(5)}_{1}$ shift 53.2 | $-0.0003$ | $-0.00007$ | 0.00029 | $-0.0223$ | $-0.0190$ | 0.0029 | $+0.000-0.025i$ | $+0.006-0.024i$ |
| $\chi^{(5)}_{1}$ shift 273.4 | $+0.0007$ | $+0.00023$ | 0.00031 | $-0.0245$ | $-0.0250$ | 0.0028 | $-0.020+0.008i$ | $-0.023+0.008i$ |
| $\chi^{(5)}_{1}$ shift 292.7 | $-0.0013$ | $-0.00010$ | 0.00030 | $-0.0038$ | $-0.0047$ | 0.0030 | $-0.020+0.001i$ | $-0.021-0.000i$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 29.9 | $+0.0009$ | $-0.00007$ | 0.00038 | $-0.0303$ | $-0.0299$ | 0.0038 | $-0.001+0.054i$ | $-0.002+0.053i$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 120.0 | $-0.0003$ | $-0.00000$ | 0.00037 | $+0.0162$ | $+0.0155$ | 0.0039 | $-0.037-0.030i$ | $-0.040-0.036i$ |
| $\chi^{(5)}_{1}$ $\times$ $\chi^{(7)}_{1}$ $D$ = 284.0 | $-0.0000$ | $+0.00003$ | 0.00037 | $+0.0035$ | $+0.0033$ | 0.0035 | $+0.031+0.019i$ | $+0.034+0.024i$ |
| $\zeta$ shift 129.0 | $-0.0013$ | $+0.00005$ | 0.00021 | $+0.0009$ | $+0.0012$ | 0.0017 | $+0.014-0.026i$ | $+0.015-0.025i$ |
| $\zeta$ shift 242.2 | $+0.0004$ | $+0.00012$ | 0.00020 | $+0.0148$ | $+0.0151$ | 0.0017 | $+0.004-0.021i$ | $+0.005-0.021i$ |

Covariances: largest $|z|$ 0.76, largest value 0.00023. $\kappa=0$ does not make the pair statistics null: $\kappa$ is the second integral of the cluster function.
The predicted $U$ and $V$ of the controls are met (largest $|z|$ of $U$: 1.16).

### 4.6 Independence at the scale of the mean spacing (R4): fails as registered

Kolmogorov distance between the distribution of $u$ and the superposition formula: median 0.0193, largest 0.0412; above the registered 0.03 in 7 of 76 replicas
(largest $\sqrt N\cdot$distance 3.2, median 1.4). Largest $|{\rm mean}\,u-\text{formula}|$: 0.0136 (registered bound 0.01). Fraction of zeros of $b$ with $u<0.1$:
0.174 to 0.222 (formula 0.200; zeros of one list would give about 0.01): no repulsion at leading order.
The replicas above 0.03 are those with the largest predicted oscillating term (not registered: mean $|V_{\rm pred}|$ 0.048 there against 0.029 elsewhere, correlation of the distance
with $|V_{\rm pred}|$ 0.47). The bound was set without the predicted correction; a first-order formula for the nearest-neighbour law with $R-1$ inserted was not derived.

### 4.7 Rules

| rule | content | outcome |
|---|---|---|
| R1a | 90 % of objects within $\max(3\,\mathrm{SE},0.004)$ | pass (56 of 56) |
| R1b | slope within $\max(3\,\mathrm{SE},0.10)$ of 1, intercept within $\max(3\,\mathrm{SE},0.002)$ | pass ($0.9996\pm0.0009$; $-0.00001\pm0.00003$) |
| R1c | sign for $\lvert\text{pred}\rvert\ge0.015$ | pass (39 of 39) |
| R1d | rms about the prediction below half the rms of the data | pass (0.00019 against 0.0306) |
| R2a | $U$: slope within $\max(3\,\mathrm{SE},0.25)$ of 1, intercept within $\max(3\,\mathrm{SE},0.01)$ | pass ($0.945\pm0.054$) |
| R2b | sign of $U$ for $\lvert U_{\rm pred}\rvert\ge0.03$ | pass (9 of 9) |
| R2c | 90 % within $\max(3\,\mathrm{SE},0.01)$ | pass (38 of 42) |
| R2d | projection of $V$: within $\max(3\,\mathrm{se},0.25)$ of 1, quadrature of 0 | pass ($0.995\pm0.046$; $+0.063$) |
| R2e | no swap term for coprime moduli | pass |
| R2f | lag-resolved slopes, 14 of 16 within $\max(3\,\mathrm{SE},0.2)$, median correlation 0.7 | pass (16 of 16; 0.992) |
| R2g | shifted objects: slope of $U$ | pass ($0.995\pm0.007$) |
| R3 | controls | pass |
| R4 | Kolmogorov distance at most 0.03, mean $u$ within 0.01, fraction in $[0.17,0.23]$ | fail (0.0412; 0.0136; fraction passes) |

## 5. Validation and independent check

Before the registration (single lists; `r222.py zeros`, all pass): first zeros ($\zeta$ 14.134725142; $\chi^{(5)}_1$ 6.18357820 by mpmath, list within $6\cdot10^{-9}$);
$N(t)-\vartheta(t)/\pi+s_0$ on the whole range of all 17 lists: $|S|\le1.545$, $|\text{mean}|\le0.0007$; unfolded spacings: mean 1.000, variance 0.142 to 0.159 (GUE 0.178; lower at these heights);
$L(1+ir,\psi)$ and $D_\psi$ against mpmath; $\kappa$ against round 217 ($3\cdot10^{-7}$); and the classical case, $\zeta$ against itself (39275 zeros, lags 0.25 to 20.25, 40 bins):
slope $0.965\pm0.008$, correlation 0.997, rms predicted 0.0510, residual 0.0041. The slope below 1 by 4 SE in this classical case is not explained (bins of width 0.5 at lags below 1 carry the weight).

After the run ([r222_check.py](../r222_check.py), own code, no import of r222.py):

- C1 (pass): zeros of $\zeta$ number 1, 2, 10, 1000, 5000 by `mpmath.zetazero` (exact to the digits of the file); 19 zeros of five characters in windows at heights 300 and 1000 by `mpmath.dirichlet` and `findroot`: largest difference $1.4\cdot10^{-6}$; own sign changes on a 0.02 grid equal the list counts.
- C2 (pass): $\tfrac1\pi\arg L(\tfrac12+it)$ by continuous variation from $\sigma=6$ against $N(t)-\vartheta(t)/\pi+s_0$ from the lists at 8 points ($\zeta$ to 20000, characters to 1504): $1.5\cdot10^{-12}$; an integer difference would be a missing zero or a wrong branch.
- C3 (pass): the covariance on 61 objects with another sampling step (0.0137): largest difference $2.2\cdot10^{-4}$ (bootstrap SE 0.0002 to 0.0006).
- C4 (pass): $\kappa$ by a plain prime sum ($p\le2\cdot10^6$, $k\le8$, own sieve) on 64 objects: at most $5.7\cdot10^{-4}$ from the closed form.
- C5 (pass): $U$ by brute force on 3 objects: identical.
- C6 (pass): the predicted $U$ of the replica ($\zeta$, $\chi^{(5)}_1$, $D=55.9$) rebuilt from scratch (`mpmath.dirichlet`, primes to $2\cdot10^6$, own window average): $+0.08536$ against $+0.08539$.
- C7 (pass): own least-squares fit: slope $0.9996\pm0.0009$; R1b recomputed: pass.

Limits: the mpmath windows cover a few units of height per character; the lists of the characters are verified complete only where C2 was evaluated (heights up to 1504) and by the mean of $S$;
the prediction side ($D_\psi$, $A_\psi$, the window averages) has one implementation, checked at two points (V4, C6) and on the classical case (V6).

## 6. Registration slips

- The first zero of $L(s,\bar\chi)$, $\chi=\chi^{(5)}_1$, is 4.13290371, not 8.45722917 as in the brief: 8.45722917 is the second zero of $L(s,\chi)$ itself. Found by mpmath before the registration.
- The first theory runs averaged $V$ over the two mirror replicas; for pairs of different parity the oscillating terms of the replicas cancel in that mean. Corrected before the registration: R2d works replica by replica.
- The registered power statement expected SE of 0.002 to 0.005 for the covariance and 0.007 to 0.012 for $U$; the run gave 0.00020 to 0.00063 and a median 0.0034.
  The covariance of $S$ is dominated by small primes whose phase averages are nearly deterministic over the window.
- R4's bound 0.03 ignored the predicted correction and fails (section 4.6).
- R2d's registered $V_{\rm pred}$ mixes the diagonal and the swap term; the swap term alone is given as a post-hoc number.
- The field `D_psi_1` of r222_theory.json (a diagnostic, used in no prediction) takes the double-precision second difference at lag $10^{-7}$, too close to $s=1$: it is off by up to $3.5\cdot10^{-3}$ (found by the check; the file is left as registered, the values quoted in section 2 come from mpmath where available).
- The checklist line of the registration counts "R2d 30" objects; the projection runs over their 52 replicas.
- The check script was cut down after its first run exceeded the CPU budget (continuous-argument test at height 4000 for characters): now 8 points, characters up to 1504.
- CPU: theory 252 s (started four times: two crashes on code errors, one full run of 350 s before the replica correction), zeros 13 s (twice), run 6 s, check 93 s (three starts: the first stopped after 7 minutes, the second failed on its line C6, which compared the diagnostic field above). Total about 24 minutes of the 30.

## 7. Classical and ours

Classical in substance (from memory, not verified): the explicit formula; Selberg's central limit theorem for $S(t)$ and $\ln|L|$ and the independence of distinct primitive
$L$-functions at leading order (Selberg; Bombieri and Hejhal); the diagonal and off-diagonal computation of the two-point function of the zeta zeros (Bogomolny and Keating) and the
ratios recipe (Conrey, Farmer, Zirnbauer; Conrey and Snaith); the absence of repulsion between zeros of different $L$-functions.
Ours, prior art not checked: the two formulas for a pair of characters, $\mathrm{cov}(S_a,S_b)=\kappa/\pi^2$ and the cross cluster function with the swap term
$W_a\bar W_b|L(1+ir,\psi)|^2A_\psi(ir)$ for equal moduli (a direct application of the recipe, so it may well be in print); the remark $A_\psi(0)=0$ for $\psi(3)=-1$; the test.
Status: heuristic laws, computed on 64 objects; no theorem.

## 8. Reading and next step

- Both statements of the brief hold and are now one formula: the amplitudes and the counting functions share the prime sum $\kappa$ (order one), the zeros feel its second
  derivative divided by $\ell^2$ (a few per cent at height $10^4$, decaying like $1/\ln^2T$).
- "Independent zeros" is a statement about the leading order only. At these heights the pair density of two lists deviates by up to 6 % at fixed lag, with a sign given by the primes.
- $\mathrm{cov}(S_a,S_b)$ is the sharpest test so far in this study: 56 objects, rms residual $2\cdot10^{-4}$ on values up to 0.058.
- Obstacle for a theorem: the diagonal step needs the off-diagonal sums to cancel on average, which for the covariance of $S$ is a joint second-moment statement
  for two Dirichlet polynomials (within reach of Selberg's method under GRH, not attempted here); the swap term needs the ratios conjecture. To break next:
  (i) the proof of $\mathrm{cov}(S_a,S_b)\to\kappa/\pi^2$ with an error term; (ii) the nearest-neighbour law to first order in $R-1$, to replace R4;
  (iii) the 4 SE deficit of the classical slope (0.965) at short lags; (iv) the same test for a pair of different conductors with a common factor, where the recipe has to be redone.
