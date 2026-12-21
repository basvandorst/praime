# Loop of 20 December 2026: the origin deficit without the model

Question (EXPERIMENTS.md, open question 1): the four-point energy of the primes in the window $[1, x]$ is 1.0–1.4 % of $D$ below the Hardy–Littlewood prediction, and only there (blocks 4–7). Is there a signature of this that needs no higher-order model?

Pipeline (own code, `origin2.py`): $f = \Lambda$ on $[y+1, y+x]$; $R(h) = \sum f(n)f(n+h)$ by FFT; main term conditioned on the residues mod $W = 2310$,
$\mathrm{main}_W(h) = \sum_a N_a N_{a+h} (W/x)(1 - h/x) S_{>11}(h)$, $N_a = \sum_{n\equiv a} f(n)$; $E_W = R - \mathrm{main}_W$; $D(h) = \sum f(n)^2 f(n+h)^2$; $h \le H = x/2$.
$e = \sum_h E_W^2/\sum_h D$. No three- or four-point terms are subtracted. Null: random sieve (one random class per odd prime $\le z$, weight 1 on odd survivors, truncated $S_z$), same pipeline. Machine: 2 cores, each window at $2^{20}$ takes a few seconds.

Answer in one line: no. Every model-free statistic tried tonight either cannot resolve 1 % of $D$ or is reproduced by the random sieve at matched density. The one that looked like a fingerprint (section 4) was the sieve model's density dependence (section 5). What stands is a constraint (section 6).

## 1. Raw residual energy: the origin is on the trend (origin2.py, origin3.py, data origin3_rows.tsv)

$e$ of the window $[kx, (k+1)x]$ divided by the mean of 12 far windows ($k$ random in $[300, 3000]$):

| $x$ | $k = 0$ | 1 | 2 | 3 | 4 | 8 | 16 | 64 |
|---|---|---|---|---|---|---|---|---|
| $2^{14}$ | 0.260 | 0.430 | 0.512 | 0.567 | 0.566 | 0.630 | 0.789 | 0.813 |
| $2^{16}$ | 0.299 | 0.455 | 0.589 | 0.561 | 0.636 | 0.666 | 0.690 | 0.800 |
| $2^{18}$ | 0.364 | 0.514 | 0.585 | 0.613 | 0.621 | 0.711 | 0.769 | 0.862 |

This factor-3 movement is the ln-weight scaling of the off-diagonal terms ($W_1/D \propto 1/\ln^2$; the review in BLOK4_5_6 saw the same: 0.197 at the origin, 0.455 far). Against the regressor $u = Hx/D$ the shifted windows (22 values of $k$ from 1 to 2048, five octaves) follow a smooth curve; extrapolating it to the origin gives a residual between −2.5 and +5.6 % of $D$ depending on the fit form (linear or quadratic in $u$), with per-window scatter 1.3–2.4 %. Without the exact higher-order model the origin cannot be resolved below about 3 % of $D$.

## 2. Count rigidity per class has no step at $k = 2$ (rigid1.py)

$R(k)$ = mean over the 480 coprime classes $a \bmod 2310$ of $(N_a - x/\varphi(W))^2$ divided by the independent-weight model variance $\sum_{n\equiv a}[(W/\varphi)\ln n - (W/\varphi)^2]$; mean over $x = 2^{14}, \dots, 2^{20}$:

| $k$ | 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 256 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|
| $R$ | 0.115 | 0.118 | 0.124 | 0.128 | 0.135 | 0.140 | 0.141 | 0.153 | 0.160 | 0.176 |

(se 0.01 each.) The primes' class counts are 6–9 times more rigid than the independent model everywhere; the profile is a slow $\ln k$, not the deficit's step between $k = 1$ and $k = 2$. Class counts enter $E_W$ only at order $\ln y$ per $h$ (the linear part is conditioned away, the quadratic part is $\sum_a \delta_a \delta_{a+h} \cdot q/x = O(\ln y)$), so count rigidity is not the mechanism.

## 3. Smoothness across octaves (nest1.py, nullnest.py)

rms deviation of $e$ from a quadratic in $j$ over the nested windows $[y_0+1, y_0+2^j]$, $j = 14, \dots, 20$, in % of mean $e$:
origin 1.26; $y_0 = 2^{20}$: 1.24; $2^{22}$: 2.67; $2^{24}$: 2.49; $2^{26}$: 3.34; $2^{28}$: 1.28; $10^9$: 3.12; $4 \cdot 10^9$: 2.98.
Random sieve ($z = 1024$, 40 realisations): median 3.42, 10th percentile 2.00, minimum 0.69; adjacent nested octaves correlate only 0.0–0.4.
The origin is at about the 3rd percentile of the null, but so are the families anchored at $2^{20}$ and $2^{28}$. No origin-specific rigidity in this statistic.

## 4. Residual variance by class of h (hclass.py, hclass2.py, hclass3.py)

Within one window, $r_p = v(p \mid h)/v(p \nmid h)$, $v = \sum_{h \text{ in class, even}} (E_W - \mathrm{mean})^2/\sum D$, cancels the window's weight scaling at first order.

$r_3$ along the shift profile $y_0 = kx$ (not blind):

| $x$ | $k = 0$ | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 64 | 256 | 1024 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $2^{18}$ | 0.870 | 0.889 | 0.894 | 0.903 | 0.919 | 0.961 | 0.965 | 0.966 | 0.882 | 0.967 | 0.968 | 0.971 |
| $2^{20}$ | 0.865 | 0.899 | 0.914 | 0.914 | 0.942 | 0.899 | 0.932 | 0.910 | 0.963 | 0.974 | 0.938 | 1.007 |

24 random far windows at $2^{20}$ ($y_0 \in [2^{21}, 2^{33}]$): mean 0.941, sd 0.045. The same ordering holds for $r_5$ and $r_7$. The effect is in the variance, not in a class offset; it survives without prime powers (origin $r_3 = 0.848$); it is spread over all $h$ (origin below the far window in 15 of 16 bins of $h$). Controls: $r_4 = v(4 \mid h)/v(h \equiv 2 \pmod{4})$ and $r_9 = v(9 \mid h)/v(3 \parallel h)$, where $S(h)$ does not change, are 0.99–1.01 in every window.

Blind test at $x = 2^{22}$ (REG_r3_2e22.md, sha256 70c8eeab…, blind22.py):

| window | $r_3$ | $r_5$ | $r_7$ |
|---|---|---|---|
| $k = 0$ | 0.9072 | 0.9300 | 0.9307 |
| $k = 1/8$ | 0.9099 | 0.9332 | 0.9389 |
| $k = 1/4$ | 0.9044 | 0.9375 | 0.9456 |
| $k = 1/2$ | 0.9235 | 0.9424 | 0.9570 |
| $k = 1$ | 0.9186 | 0.9491 | 0.9575 |
| $y_0 = 2^{27}$ | 0.9681 | 0.9787 | 0.9740 |
| $y_0 = 2^{29}$ | 0.9892 | 0.9753 | 0.9497 |
| $y_0 = 2^{31}$ | 0.9670 | 0.9582 | 0.9862 |
| $y_0 = 10^9$ | 0.9513 | 0.9787 | 0.9831 |
| $y_0 = 3 \cdot 10^9$ | 0.9404 | 0.9903 | 0.9820 |
| $y_0 = 5 \cdot 10^9$ | 0.9965 | 0.9801 | 0.9746 |

P1 (origin $r_3 < 0.90$): FAIL (0.907). P2 (origin below $k = 1/8$, 1/4, 1/2, 1): 3 of 4. P3 (origin below all six far windows): 6 of 6. P4 ($r_5 < 0.95$, $r_7 < 0.97$, both below the far means 0.977, 0.975): pass. Registered verdict: FAIL on P1. The ordering near < far is real at $2^{18}$, $2^{20}$, $2^{22}$; what it means is in the next section.

Two controls that fail for a known reason: constant weight (prime indicator) gives $r_3 = 1.43$ at the origin, and the pinned sieve ($z$-rough numbers, $z = x^{0.56}$, whose origin window is the primes above $z$) gives 1.38; both from the density gradient $1/\ln n$ across $[1, x]$, which the class-conditioned main term does not model and which enters $E$ as an offset $\propto S(h)$. $\Lambda$-weights remove the gradient.

## 5. The class ratio is the sieve model's density dependence (hclass4.py)

Random sieve at $x = 2^{20}$, 8 realisations per $z$ (sd of one realisation after $\pm$):

| $z$ | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---|---|---|---|---|---|---|
| $1/\rho$ | 6.3 | 8.8 | 10.0 | 11.2 | 12.4 | 13.6 | 14.9 | 16.1 | 17.3 |
| $r_3$ | $0.793 \pm 0.031$ | $0.854 \pm 0.018$ | $0.873 \pm 0.019$ | $0.895 \pm 0.019$ | $0.895 \pm 0.040$ | $0.919 \pm 0.054$ | $0.908 \pm 0.046$ | $0.950 \pm 0.020$ | $0.944 \pm 0.020$ |
| $r_{11}$ | 0.862 | 0.903 | 0.942 | 0.959 | 0.969 | 0.981 | 0.983 | 0.988 | 0.988 |
| $r_{13}$ | 0.825 | 0.875 | 0.911 | 0.918 | 0.938 | 0.954 | 0.955 | 0.958 | 0.971 |
| $r_4$ | 0.999 | 0.999 | 1.000 | 1.001 | 1.002 | 0.998 | 0.997 | 0.999 | 0.998 |

($\rho = \frac{1}{2} \prod_{3\le p\le z}(1 - 1/p)$ is the survivor density; $1/\rho$ for $z = 1024$ was read from the $z = 512$ and 2048 rows.) The class ratios of the random sieve rise steadily with the sieve depth, i.e. fall with the density, while the controls $r_4$, $r_9$ stay at 1.

Prime windows at $2^{20}$ with their effective density $\rho_{\mathrm{eff}} = (Hx/D)^{1/2} = 1/\langle \ln n \rangle$:

| window | $1/\rho_{\mathrm{eff}}$ | $r_3$ | $r_{11}$ | $r_{13}$ | null $r_3$ at this $1/\rho$ |
|---|---|---|---|---|---|
| $k = 0$ | 11.2 | 0.865 | 0.962 | 0.926 | 0.895 |
| $k = 1/8$ | 11.5 | 0.899 | 0.953 | 0.932 | 0.90 |
| $k = 1/4$ | 11.7 | 0.914 | 0.971 | 0.935 | 0.90 |
| $k = 1/2$ | 12.0 | 0.914 | 0.980 | 0.929 | 0.90 |
| $k = 1$ | 12.3 | 0.942 | 0.982 | 0.963 | 0.91 |
| $k = 2$ | 12.8 | 0.899 | 0.987 | 0.954 | 0.91 |
| $k = 4$ | 13.3 | 0.932 | 0.974 | 0.947 | 0.92 |
| $k = 16$ | 14.5 | 0.910 | 0.997 | 0.960 | 0.92 |
| $k = 64$ | 15.6 | 0.963 | 0.987 | 0.977 | 0.94 |
| $k = 256$ | 16.9 | 0.974 | 1.002 | 0.938 | 0.95 |
| $k = 1024$ | 18.0 | 0.938 | 0.981 | 0.981 | 0.95 |
| $y_0 = 10^9$ | 17.9 | 0.965 | 1.009 | 0.954 | 0.95 |
| $y_0 = 4 \cdot 10^9$ | 19.1 | 0.959 | 0.993 | 0.961 | 0.95 |

The primes follow the null's density curve at every $k$ within the single-window scatter (0.02–0.05), the origin included: origin 0.865 against $0.895 \pm 0.019$; across octaves the origin minus the density-matched null is −0.03 ($2^{20}$), −0.01 ($2^{18}$, $1/\rho = 11.5$), +0.01 ($2^{22}$, $1/\rho = 14.3$). The slope of the null, about 0.034 in $r_3$ per unit of $\ln y$, predicts the rise from $k = 0$ to $k = 1$ ($\Delta \ln y \approx 1.4$) as +0.048; measured +0.049 at $2^{18}$ and +0.077 at $2^{20}$. The profile of section 4 is the window's prime density, which is $1/\ln x$ near the origin and $1/\ln y$ far away. Nothing in the class ratios is specific to the origin.

## 6. What stands

- Negative: the origin deficit of blocks 4–7 has no counterpart in the raw residual energy (resolution 3 % of $D$), in count rigidity, in nested-octave smoothness, or in the residual variance by class of $h$. Each of these is either dominated by the $1/\ln$ scaling or reproduced by the random sieve at matched density.
- A constraint: at the origin the class $3 \mid h$ has, relative to the model at matched density, $-0.01 \pm 0.015$ in $r_3$ (mean of three octaves). A deficit of 1.2 % of $D$ (about 6 % of $e$ at the origin) concentrated in the $3 \mid h$ class would show as −0.09. So the deficit is not concentrated in the classes $p \mid h$ for small $p$; it is spread over classes or sits in the classes $p \nmid h$.
- A tool: $r_p$ is a sensitive, weight-free measure of the effective sieve depth of a window; it reads $1/\rho$ to about $\pm 1$ from a single window at $2^{20}$.
- Lesson: a within-window ratio removes the weight scaling but not the density dependence of the higher-order terms; a null at matched density is needed before any class statistic is read as an anomaly. The registered threshold P1 was set from two octaves and the directional clauses P2–P4 were satisfiable by the density trend alone; the registration should have included the density-matched null as the comparison.

Status: computed, not blind (sections 1–3, 5); section 4's blind test is registered, run, and failed on its threshold clause. All numbers come from the scripts in this folder.

## 7. A random sieve as empirical reference, and the sieve-depth hypothesis (varsieve.py, varsieve2.py, varsieve3.py)

Idea: a random sieve whose depth grows with position like the primes' own ($p$ acts on integers $n \ge p^{1/\theta}$), weight $1/\rho(n)$ with the exact expected density $\rho(n) = \frac{1}{2}\prod_{p \le n^\theta}(1 - 1/p)$, through the same pipeline, as a model-free HL reference for the origin window. Nested origin windows $j = 14, \dots, 20$, 40 realisations (se of the mean after $\pm$); far window $[2^{28}, 2^{28} + 2^{20}]$, 16 realisations.

| reference | origin $2^{14}$ | $2^{16}$ | $2^{18}$ | $2^{20}$ | far $2^{20}$ |
|---|---|---|---|---|---|
| $e$ primes | 0.1447 | 0.1733 | 0.2056 | 0.2280 | 0.5093 |
| depth $n^{0.5}$ (density $1.12/\ln n$) | 0.1545 | 0.1663 | 0.1888 | 0.2106 | 0.4616 |
| primes − sieve, % | $-6.4 \pm 0.8$ | $+4.2 \pm 0.8$ | $+8.9 \pm 0.5$ | $+8.3 \pm 0.4$ | $+10.3 \pm 0.6$ |
| depth $n^{0.5615}$ (density $1/\ln n$) | 0.2076 | 0.2304 | 0.2600 | 0.2836 | 0.5336 |
| primes − sieve, % | $-30.3 \pm 1.1$ | $-24.8 \pm 0.6$ | $-20.9 \pm 0.7$ | $-19.6 \pm 0.5$ | $-4.6 \pm 0.9$ |
| depth $n^{0.5}$ thinned to $1/\ln n$, weight $\ln n$ | 0.2169 | 0.2443 | 0.2714 | 0.3036 | 0.5305 |
| primes − sieve, % | $-33.3 \pm 1.5$ | $-29.1 \pm 1.0$ | $-24.3 \pm 0.6$ | $-24.9 \pm 0.8$ | $-4.0 \pm 0.8$ |

No random sieve reproduces the primes: the residual energy of a random sieve rises steeply with its depth (0.21 → 0.28 at $2^{20}$ between $\theta = 0.5$ and 0.5615) and with Poisson thinning, so density and depth cannot be matched at once. The one robust contrast: against the density-matched references the primes are 20–25 % below at the origin and 4–5 % below in the far window. This is a property of the references, not a measurement of the deficit (blocks 4–7 compare with the full singular series, where far windows agree to 0.1 %).

Why no finite-depth random sieve is the HL model: the singular series is the renormalised infinite-depth limit (each prime carries the factor $(1 - 1/p)^{-2}$); a random sieve of depth $\sqrt{n}$ has density $2e^{-\gamma}/\ln n = 1.12/\ln n$ and 26 % too many pairs, the known failure of the sieve heuristic by Mertens' constant. The 20–25 % gap at the origin is this heuristic's error, not a property of the primes.

A mechanism that the sign refutes. One might hope the deficit is the redundancy of the primes above $\sqrt{x}$: in $[1, x]$ every multiple of $p > \sqrt{x}$ is already composite, so these primes do no independent sieving there, while in a far window the primes up to $\sqrt{y}$ do; HL with the full product would then assign the origin window four-point energy that is not there. X35 cycle 3 measured the reference with the product cut at $z$ against the full product ($x = 8192$): cut minus full = +0.40 ($W = 2310$), +0.57 ($W = 210$), +4.4 ($W = 2$) percent of $D$. The cut reference is higher. Against a reference that leaves out the primes above $\sqrt{x}$ the primes' deficit would be larger (about 1.6–1.8 % of $D$), not zero. My random sieves say the same: at equal density the deeper sieve ($\theta = 0.5615$) has less residual energy (0.284) than the shallow one thinned to that density (0.304); more sieve structure means less energy. The origin deficit therefore has the sign of more correlation than HL, not of missing sieve depth. The redundancy idea is dead as a mechanism for the deficit.

What this leaves for the next loop: the deficit is a 1 % shortfall of four-point energy relative to the full singular series, present only when the window includes $[1, {\sim}x/2]$, not concentrated in the classes $p \mid h$, not carried by class counts, with the sign of extra rigidity. The remaining candidates are the lower-order terms of the four-point Hardy–Littlewood asymptotics themselves (the conjecture is an asymptotic; its error at the origin, where the window's $n$ range from 1 to $x$ and the local factors for $n < p$ are not those of a uniform residue, need not match the far-window error), and these are a derivation task, not a measurement one.

## 8. A deterministic toy with the same deficit: the pinned sieve in the origin window (rough1.py–rough4.py)

Object: the $z$-rough numbers $\{n \le x : n \text{ odd}, \gcd(n, P_z) = 1\}$, i.e. the sieve with every class pinned at 0 (this is what the primes are, with $z = \sqrt{n}$). Three references through the same pipeline: translates $[y, y+x]$ with $y \in [2^{28}, 2^{30}]$ (12 windows), the sieve with one random class per prime in the origin window (12 realisations), and the main term $S_z$. Density gradient (Buchstab) removed by weights $1/d(n)$ in two independent ways: $d(n) = \omega(\ln n/\ln z)/\ln z$ (Buchstab's function, integrated numerically) and the block density over $2^{15}$ numbers (interpolated). The two agree to 1 %; with constant weight the gradient dominates ($e = 0.21$ against 0.06 at $z = 128$), which is the artefact behind the constant-weight controls of section 4.

$e = \sum E_W^2/\sum D$ (block weights); $d = (\mathrm{pinned} - \mathrm{translates})/\mathrm{translates}$; $u = \ln x/\ln z$:

| $x$ | $z$ | $u$ | pinned | translates | random classes | $d$ |
|---|---|---|---|---|---|---|
| $2^{16}$ | 32 | 3.20 | 0.0209 | $0.0208 \pm 0.0005$ | $0.0208 \pm 0.0003$ | 0 % |
| $2^{16}$ | 64 | 2.67 | 0.0586 | $0.0642 \pm 0.0010$ | $0.0655 \pm 0.0013$ | −8.7 % |
| $2^{20}$ | 32 | 4.00 | 0.0038 | $0.0037 \pm 0.0000$ | $0.0037 \pm 0.0001$ | +3 % |
| $2^{20}$ | 64 | 3.33 | 0.0173 | $0.0204 \pm 0.0001$ | $0.0205 \pm 0.0001$ | −15 % |
| $2^{20}$ | 128 | 2.86 | 0.0490 | $0.0597 \pm 0.0004$ | $0.0599 \pm 0.0004$ | −18 % |
| $2^{20}$ | 256 | 2.50 | 0.1045 | $0.1147 \pm 0.0010$ | $0.1167 \pm 0.0011$ | −9 % |
| $2^{20}$ | 512 | 2.22 | 0.1850 | $0.1807 \pm 0.0016$ | $0.1837 \pm 0.0017$ | +2 % |
| $2^{20}$ | 1024 | 2.00 | 0.2315 | $0.2393 \pm 0.0021$ | $0.2458 \pm 0.0032$ | −3.3 % |
| $2^{22}$ | 128 | 3.14 | 0.0289 | $0.0381 \pm 0.0002$ | $0.0380 \pm 0.0002$ | −24 % |
| $2^{22}$ | 256 | 2.75 | 0.0641 | $0.0828 \pm 0.0003$ | $0.0823 \pm 0.0006$ | −23 % |
| $2^{22}$ | 512 | 2.44 | 0.1265 | $0.1395 \pm 0.0008$ | $0.1405 \pm 0.0020$ | −9 % |
| $2^{22}$ | 2048 | 2.00 | 0.2479 | $0.2511 \pm 0.0014$ | $0.2583 \pm 0.0015$ | −1.3 % |

($2^{16}$ with $z \ge 128$ is excluded: $z^2 \ge x/4$ and two blocks cannot remove the gradient.) The pinned sieve has less energy than both references, by 9–24 % for $2.4 \le u \le 3.3$ at $x \ge 2^{20}$, by 1–3 % at $u = 2$ (where the pinned set is the primes above $z$; blocks 4–7 measured 1.0–1.4 % against the full singular series), and nothing at $u \ge 3.2$ with $z = 32$. At fixed $u$ the deficit grows with $x$ ($u \approx 3.2$: 0 %, −15 %, −24 % at $2^{16}$, $2^{20}$, $2^{22}$). X35's pinned-sieve result (0.81–0.88 of a translate, constant weight) is confirmed and is not a gradient artefact.

Profile in the shift $k$ (window $[kx+1, (k+1)x]$, $d$ against the far value):

| $k$ | 0 | 1/8 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 256 |
|---|---|---|---|---|---|---|---|---|---|
| $2^{20}$, $z = 128$ | −18 % | −22 % | −22 % | −18 % | −13 % | −11 % | +3 % | +2 % | −1 % |
| $2^{22}$, $z = 256$ | −23 % | −22 % | −22 % | −18 % | −15 % | −15 % | −9 % | −4 % | +1 % |

Intact to $k = 1/4$, falling through $k = 1/2$–2, gone by $k = 4$–16: the shape of block 7's profile for the primes (intact to 1/4, 0.74 at 1/2, 0.77 at 1, 0 at 2–3), a little slower. The symmetric window $[-x/2, x/2)$ has $e = 0.1127$ ($z = 128$) and 0.1480 ($z = 256$): 1.8–1.9 times the far value. The pinned pattern is mirror-symmetric about 0 (every class is 0), so the pairs of the two halves coincide; the ray from the symmetry point has a deficit, the interval centred on it nearly double.

Not additive over primes (rough4.py, $x = 2^{20}$, $z = 128$, 12-class samples for $p > 23$): with all other classes at 0 and one class $a_p$ varied, $e(a_p = 0) - \mathrm{mean}_a\, e(a_p)$ is negative for every $p$: −0.011 ($p = 3$), −0.009, −0.009, −0.004 (5, 7, 11), −0.026 (13), −0.016, −0.015, −0.009 (17, 19, 23), then −0.005 … −0.0003 for 29 … 127. The sum, −0.134, is eleven times the whole deficit (−0.012): the deficit needs every class at 0 at once. Moving the class of $p = 13$, 17 or 19 alone puts $e$ above the random mean (0.075, 0.065, 0.064 against 0.061); moving $p = 3$, 5, 7, 11 alone (inside $W = 2310$) gives the random mean.

Reading. $1_{\gcd(n, P) = 1} = \sum_{d \mid P} \mu(d) 1_{d \mid n}$: a Möbius sum of lattices that all pass through 0. In a window starting at the anchor every lattice's counting error has the same sign structure (the anchor itself lies just outside), and the errors of different $(d_1, d_2)$ add coherently in $E(h) = \sum \mu(d_1)\mu(d_2) \cdot [\text{error of counting } n \equiv 0 \pmod{d_1},\ n \equiv -h \pmod{d_2}]$; a random-class sieve has the same lattices with independent offsets, incoherent errors, and the mean energy. $\sum_h E^2$ for the anchored configuration is a specific value of an explicit function on the torus $\prod \mathbb{Z}/p$ (the class vector), and the deficit is the sum of its non-trivial Fourier modes, which all take the value 1 at the all-zero vector. That sum is computable prime by prime and in closed form; the single-prime table says the low modes alone do not give it (the sum of single-prime responses overshoots eleven-fold), so the mixed modes (several primes) carry it with the opposite sign. This is the derivation for the next loop: an exact finite computation on a deterministic set, no primes involved, whose $u = 2$ case is the primes' origin deficit.

Status: computed, not blind; three x, two normalisations, two references, all from the scripts in this folder (rough1.py constant/Buchstab weights, rough2.py block weights and references, rough3.py profile and symmetric window, rough4.py single-prime responses).

### 8b. More on the toy (rough5.py–rough7.py)

More of the $(x, z)$ grid (block weights; 10 translates, 10 random): $2^{18}$, $z = 64$: pinned 0.0289 against $0.0372 \pm 0.0003$ and 0.0370 (−22 %); $2^{22}$, $z = 64$: 0.0086 against 0.0107 and 0.0108 (−20 %). Cases with $e$ below about 0.02 ($z = 32$ anywhere; $e = 0.001$–0.02) scatter between −18 % and +3 % and are not trusted: the residual there comes from five primes only. Cases where the first block of $2^{15}$ contains the whole region $n < z^2$ ($2^{16}$ with $z \ge 128$; $2^{18}$ with $z = 128$, which gave −1.4 %) are not trusted either: the gradient is not removed. The trusted set: −9 % ($2^{16}$, 64), −22 % ($2^{18}$, 64), −15, −18, −9, −3 % ($2^{20}$; 64, 128, 256, 1024), −20, −24, −23, −9, −1.3 % ($2^{22}$; 64, 128, 256, 512, 2048).

Where in $h$ (rough6.py, $2^{20}$, $z = 128$, 16 bins, pinned/random): 0.90 in the first bin ($h \le x/32$), 0.75–0.78 for $x/32 < h \le x/4$, rising to 0.81–0.88 for $h > x/4$. Spread over all $h$, strongest at intermediate $h$.

Shape against the anchor position (rough5.py, $2^{20}$, $z = 128$; all classes equal to the anchor $y_0 = t \cdot x \bmod p$, window $[1, x]$, $e$/far):

| $t$ | −1 | −1/2 | −1/4 | −1/8 | −1/32 | 0 | 1/32 | 1/8 | 1/4 | 3/8 | 1/2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $e$/far | 0.872 | 0.818 | 0.783 | 0.777 | 0.778 | 0.820 | 0.799 | 0.851 | 1.070 | 1.356 | 1.888 |

Exactly symmetric about $t = 1/2$ (mirror). Outside the window the deficit is 22 % for anchors between $x/32$ and $x/4$ away, 18 % at $x/2$, 13 % at $x$, and the value at $t = 0$ (0.820) is a little above its neighbours, probably the first block's residual gradient. Inside the window $e/\mathrm{far} \approx 0.78 + 4.4 t^2$ up to the centre: the energy grows with the square of the length of the mirror-symmetric part.

Not a one- or two-lattice effect (rough7.py, $2^{20}$): with only the primes $\le 13$ sieving and $a_{13}$ varied, $e(a_{13} = 0)$ is 1.11 times the mean over $a_{13} \ne 0$ (an excess, $e \approx 7 \cdot 10^{-5}$); with primes $\le 17$ and $(a_{13}, a_{17}) \in \{(0,0), (0,r), (r,0), (r,r)\}$: 0.00020, 0.00019, 0.00017, 0.00017, the all-pinned case the largest. Together with the single-prime responses of 8: the deficit is collective; it appears only when many lattices share the anchor, and partial pinning gives an excess.

Not done: a check with $W = 210$ (the run used the singular-series tail from 13 with $W = 210$, which leaves out $p = 11$ and is invalid; to redo with a tail from 11).

### 8c. The mechanism is the mirror symmetry (rough9.py)

Three two-class sieves in the origin window $[1, x]$ (odd $n$; two classes removed per odd prime $\le z$, so equal density; main term with the exact truncated two-class singular series of each configuration; block weights; 10 realisations each):

| $x = 2^{20}$ | $z = 64$ | $z = 128$ |
|---|---|---|
| (A) classes $\{a_p, -a_p\}$: pattern mirror-symmetric about 0, not multiplicatively closed, 0 survives | $0.1547 \pm 0.0012$ | $0.3083 \pm 0.0028$ |
| (B) classes $\{a_p, b_p\}$ random: no symmetry | $0.1693 \pm 0.0025$ | $0.3290 \pm 0.0029$ |
| (C) classes $\{0, a_p\}$: the anchor class without symmetry | $0.1730 \pm 0.0031$ | $0.3269 \pm 0.0018$ |
| A/B | 0.914 | 0.937 |
| C/B | 1.02 | 0.99 |

The symmetric sieve has the deficit ($5\sigma$ at both $z$), the anchor class alone has none. So the origin deficit is produced by the mirror symmetry of the pattern about the window's edge, not by multiplicative closure and not by the removed class 0 as such. The primes are mirror-symmetric about 0 (the pattern of $\pm p$), which is why the window $[1, x]$ and no other window has it; the one-class pinned sieve is the extreme case (all classes 0 is the only symmetric one-class configuration), and its deficit is larger (15–24 %) than the two-class symmetric sieve's (6–9 %).

Why a ray from a symmetry point has less four-point energy (sketch of the derivation). Write the pair count as the Möbius sum $R(h) = \sum_{d_1,d_2 \mid P} \mu(d_1)\mu(d_2) N(d_1, d_2, h)$, $N = \#\{n \in [1, X] : n \text{ in the removed class of } d_1,\ n + h \text{ in that of } d_2\}$, $X = x - h$; each $N$ is $X/m$ plus a counting error $e_m(c) \in (-1, 1)$ for the solution class $c \bmod m = [d_1, d_2]$. $E(h)$ is the Möbius sum of the errors. For a mirror-symmetric pattern the term $(d_1, d_2)$ with class $c$ has a partner, the mirrored term with class $c' = -c - h \bmod m$ (for the pinned sieve it is the term $(d_2, d_1)$), same sign and same $m$, and the two errors add to $e_m(c) + e_m(c') = e_{2X+h+1}(c) - e_{h+1}(c)$: the error of one count over the long interval $[-X-h, X]$ minus the error over the short straddle interval $[-h, 0]$. Two hit-tests on intervals of length $X$ become one hit-test on an interval of length $2X$: for a modulus $m \gtrsim X$ the variance drops from $2(X/m)(1 - X/m)$ to $(2X/m)(1 - 2X/m)$, a reduction of $2(X/m)^2$, second order in $X/m$, so the deficit comes from the moduli $m = [d_1, d_2]$ comparable to the window; for $m \ll X$ the errors are $O(1)$ and nothing is gained; for $m \gg X$ nothing either. A generic window has no partner terms. This explains: (i) the collectivity (the partner of a term exists only if every prime in $d_1 d_2$ is pinned symmetrically, so unpinning one prime removes the pairing from most terms with large $m$; sections 8, 8b), (ii) the absence of the effect for one or two lattices ($m \ll X$), (iii) the symmetric two-class result (the pairing is between the sign choices $\pm a_p$), (iv) the doubled energy of the centred window (both partners inside the window add coherently instead of pairing), (v) the slow decay with the shift $k$ (the pairing survives for moduli $m \gtrsim kx$, and the straddle interval grows). To be turned into numbers: the Möbius sum over pairs with $m \sim X$ with the signs $\mu(d_1)\mu(d_2)$, and its dependence on $u = \ln x/\ln z$ (strongest at $u \approx 3$, 1–3 % at $u = 2$, which is the primes).

Status: computed, not blind (10 realisations per cell, two z). The derivation is a sketch.

### 8d. The pairing sketch fails quantitatively; what the toy deficit is worth in units of $D$ (rough10.py–rough12.py)

Mirror identity (rough10.py, pinned sieve, $x = 2^{20}$, $z = 128$, symmetric block weights). With $w(-n) = w(n)$ the counts obey $R_{\mathrm{long}}(h) = 2R_{\mathrm{ray}}(h) + R_{\mathrm{strad}}(h)$ exactly (checked to $5 \cdot 10^{-9}$), where long = $[-x, x-1]$, ray = $[1, x]$, strad = the Goldbach-type pairs $m + m' = h$, $m, m' \le h$. Energies ($\sum E^2$ over $h \le x/2$): $Q_{\mathrm{ray}} = 1.546 \cdot 10^{12}$, $Q_{\mathrm{long}} = 5.827 \cdot 10^{12}$, $Q_{\mathrm{strad}} = 1.838 \cdot 10^{12}$, $\sum E_{\mathrm{long}} E_{\mathrm{strad}} = 0.740 \cdot 10^{12}$, $\sum E_{\mathrm{ray}} E_{\mathrm{strad}} = -0.549 \cdot 10^{12}$ (correlation −0.33). Generic references from 8 far translates: $Q_{\mathrm{gen}}(x) = 1.882 \pm 0.020 \cdot 10^{12}$, $Q_{\mathrm{gen}}(2x) = 3.299 \pm 0.023 \cdot 10^{12}$. So: $Q_{\mathrm{ray}}/Q_{\mathrm{gen}}(x) = 0.822$ (the deficit); $Q_{\mathrm{long}}/Q_{\mathrm{gen}}(2x) = 1.77$ (the centred interval is not generic); growth $Q_{\mathrm{gen}}(2x)/Q_{\mathrm{gen}}(x) = 1.753 = 2^{0.81}$. The sketch of 8c ("the two halves become one generic count") predicts $Q_{\mathrm{ray}} \approx \frac{1}{4} Q_{\mathrm{gen}}(2x) = 0.44\, Q_{\mathrm{gen}}(x)$, or 0.49 with the straddle terms: a 51–56 % deficit against the measured 18 %. The sketch is wrong as a quantitative mechanism; it is kept only as the observation that the ray and the straddle discrepancies are anticorrelated.

Reformulation that makes 8c and the references one statement. Every one-class sieve pattern (classes $c_p$) is mirror-symmetric about the point $m \equiv c_p \cdot 2^{-1} \pmod{p}$ for all $p$, i.e. about one point mod $P = \prod p$, and every two-class pattern $\{a_p, b_p\}$ about $m \equiv (a_p + b_p) \cdot 2^{-1}$. The random-class sieve at the origin is therefore the pinned pattern at a uniformly random distance from its symmetry point, and so is a far translate. The whole content of 8–8c is one function: the energy $e(y)$ of a window at distance $y$ from the symmetry point of the pattern, measured in 8b ($e/\mathrm{far} = 0.78 + 4.4t^2$ inside the window, −22 % for the point up to $x/4$ outside, decaying to the generic value by $4x$–$16x$). The $\{a, -a\}$ and $\{0, a\}$ results are its values at $y = 0$ and at random $y$.

Cosets (rough11.py, $W = 4620$, lags $h \equiv 0 \pmod{4}$). The pattern restricted to $n \equiv 1 \pmod{4}$ has no symmetry point ($2m \equiv 1 \pmod{4}$ is impossible); it keeps part of the deficit: $x = 2^{20}$, $z = 128$: all odd −18.6 %, coset 1 mod 4 −5.9 %, coset 3 mod 4 −9.3 % (se 1 %); $x = 2^{22}$, $z = 256$: −22.2, −5.9, −8.6 %. The two cosets' discrepancies are mirror images of each other, and the union's deficit is partly in each coset, partly in their covariance. Symmetry describes which configurations have the deficit; it is not yet a mechanism.

Units. $e = \sum E^2/\sum D$ is the sieve's fluctuation energy in units of the Poisson scale $D$, and it is small (0.02–0.25): a sieve is rigid. The primes' $\varepsilon$ is 1.0–1.4 % of $D$. In the same units (rough12.py, 16 translates, $\Delta_D = 100(e_{\mathrm{far}} - e_{\mathrm{pinned}})$):

| $u$ | $x = 2^{18}$ | $2^{19}$ | $2^{20}$ | $2^{21}$ | $2^{22}$ | $2^{23}$ |
|---|---|---|---|---|---|---|
| 2.0 ($z = \sqrt{x}$) | $0.81 \pm 0.10$ | $0.56 \pm 0.16$ | $0.58 \pm 0.06$ | $0.55 \pm 0.10$ | $0.44 \pm 0.05$ | $0.49 \pm 0.06$ |
| 2.5 ($z = x^{0.4}$) | | $0.34 \pm 0.10$ | $1.18 \pm 0.06$ | $1.69 \pm 0.08$ | $1.62 \pm 0.05$ | |

(% of $D$; relative to $e_{\mathrm{far}}$: −2.2 to −2.5 % at $u = 2$, −3 to −14 % at $u = 2.5$.) At $u = 2$, where the pinned pattern in $[1, x]$ is $\{1\} \cup \{\text{primes in } (\sqrt{x}, x]\}$, the deficit is 0.4–0.8 % of $D$ over five octaves (64 translates at $2^{18}$, $2^{20}$, $2^{22}$, $2^{23}$: 0.81, 0.58, 0.44, 0.49; relative −3.6, −2.4, −1.8, −1.9 %), falling slowly with $x$ and about one sd1 of a single generic window. $x = 2^{16}$, $2^{17}$ (2 and 4 blocks of $2^{15}$) are invalid: the block weights leave the gradient and the pinned window comes out above the far value (+74, +16 %). At $u = 2.5$ it grows with $x$ to 1.6–1.7 % of $D$ (5–8 sd1). The primes' 1.0–1.4 % of $D$ is measured against the full singular series with $\Lambda$ weights and a different decomposition (X34), the toy's 0.57 % against depth-$\sqrt{x}$ translates with block weights, and X35 cycle 3 puts the two references 0.4–0.6 % of $D$ apart, so the two numbers are of the same order but not yet comparable to better than a factor 2–3. A common pipeline for the primes and the toy is the next step.

### 8e. Primes and toy in one pipeline (rough13.py, $x = 2^{20}$, $z = \sqrt{x} = 1024$, block weights, $W = 2310$, 12 translates)

| set, window, main term | $e$ |
|---|---|
| (a) odd primes in $[1, x]$, $S_z$ | 0.23332 |
| (b) odd primes in $[1, x]$, full $S$ | 0.23270 |
| (c) pinned $z$-rough numbers in $[1, x]$, $S_z$ (the toy) | 0.23154 |
| (d) $z$-rough numbers in far windows, $S_z$ | $0.23803 \pm 0.00163$ |
| (e) primes in far windows, full $S$ | $0.54945 \pm 0.00453$ |

In % of $D$: primes − toy at the origin +0.18 (the sets differ by the primes $\le \sqrt{x}$ and by the number 1); the reference shift full $S - S_z$ is −0.06 for the primes in this statistic (X35 cycle 3 found +0.4–0.6 in the bilinear statistic: the $W$-conditioning absorbs most of it here); toy deficit (d) − (c) = 0.65; primes against the toy's far reference (d) − (a) = 0.47. Far prime windows (e) are 2.4× the origin value and are no reference (the off-diagonal part scales with the weights; section 1).

So, in one pipeline, the primes in $[1, x]$ have 0.47 % of $D$ less energy than generic $\sqrt{x}$-rough sets, and the $\sqrt{x}$-rough numbers pinned at 0 have 0.65 % less: the primes' origin deficit is the $u = 2$ case of the pinned-sieve deficit, to the resolution of this statistic (0.16 % of $D$). Primality plays no role: the deficit is a property of the sieve pattern $\{n : (n, P_z) = 1\}$ in a window that starts at its symmetry point, a finite deterministic quantity for every $(x, z)$. The remaining question is its value and its mechanism as a function of $(x, u)$, with the data of 8–8d: 0.4–0.8 % of $D$ at $u = 2$ over $2^{18}$–$2^{23}$, 1.2–1.7 % at $u = 2.5$ for $x \ge 2^{20}$, 9–24 % of the sieve's own energy at $u \approx 3$.

### 8f. Parity, and the exhaustive small toy (rough15.py, rough16.py)

The prime 2 plays no role: at $x = 2^{20}$, $z = 128$, the all-parity $P$-rough numbers (2 not sieved) have $\Delta_D = 1.07 \pm 0.02$ % of $D$ (−22.4 % relative, 13 sd1 below the translates) and the odd ones $1.06 \pm 0.04$ (−17.8 %, 7 sd1). The deficit in units of $D$ is the same with and without the parity condition.

Exhaustive small toys (period $P_2 = 2\prod p$, every window start $y \bmod P_2$, exact periodic main term $C(h)(x - h)$, per-window density normalisation, no block weights): $z = 13$, $x = 4096$ (30,030 windows): $e(0)/\mathrm{mean} = 0.828$, quantile 0.15; $z = 17$, $x = 8192$ (510,510 windows): 0.815, quantile 0.073; all-parity $z = 13$: 1.44 (quantile 0.96), $z = 17$: 0.781 (quantile 0.05). Window-to-window scatter sd/mean = 0.15–0.20, so in these toys the origin window is only about one sd below the mean and the sign is not stable (the $z = 13$ all-parity case is an excess). The extreme windows are the symmetric ones: centred at 0 or at $P$ (the two even symmetry points) 1.7–2.2× the mean, centred at $P/2$ (odd rough on one side mirrored into even rough on the other) 0.55×, the minimum over all windows. The window starting at $P$ (even rough numbers from their symmetry point) gives 0.93–0.97 at $z = 13$, 0.78 at $z = 17$. Alignment of the window start with the lattices ($p \mid y$, or the number of primes dividing $y$) changes $e$ by less than 1 %. Lesson: the small periodic toys show the symmetric-window structure but have too much scatter for the 1–20 % origin deficit; the $x \ge 2^{18}$ toys with 12–64 translates (7–13 sd1) are the instrument.

### 8g. What the deficit is, exactly (derivation plan; the cluster restriction below is refuted in 8l, the identity stands)

Take $f(n) = 1_{(n, P) = 1}$ with $P = \prod_{p \le z} p$ (weights left out), the window $[y+1, y+X]$, and the exact periodic pair density $C(h)$. Ramanujan's expansion $f(n) = \sum_{d \mid P} (\mu(d)/d) \sum_{(a, d) = 1} e(an/d) = \sum_\theta c_\theta e(\theta n)$ over the Farey fractions $\theta = a/d$, $d \mid P$, with $c_\theta = \mu(d)/d$. Then

$$E_y(h) = \sum_{\theta, \theta' : \theta + \theta' \not\equiv 0} c_\theta c_{\theta'} e(\theta' h) e((\theta + \theta')y) G_X(\theta + \theta'), \quad G_X(\varphi) = \sum_{n=1}^{X} e(\varphi n),$$

the diagonal $\theta' = -\theta$ being the main term $C(h)X$. Squaring and summing over $h \le H$ with the kernel $K_H(\psi) = \sum_{h \le H} e(\psi h)$:

$$\sum_h E_y(h)^2 = \sum_{\theta_1, \theta_1', \theta_2, \theta_2'} c_{\theta_1} c_{\theta_1'} c_{\theta_2} c_{\theta_2'} K_H(\theta_1' - \theta_2') G_X(\varphi_1) \overline{G_X(\varphi_2)} e((\varphi_1 - \varphi_2) y), \quad \varphi_i = \theta_i + \theta_i'.$$

The average over $y$ (a far translate or a random class vector, which by 8d is the same thing) keeps only $\varphi_1 \equiv \varphi_2$. The origin deficit is therefore exactly the sum over $\varphi_1 \not\equiv \varphi_2$ at $y = 0$:

$$\Delta = \sum_{\varphi_1 \not\equiv \varphi_2} c\, c\, c\, c \cdot K_H(\theta_1' - \theta_2') G_X(\varphi_1) \overline{G_X(\varphi_2)},$$

a finite sum of products of Möbius weights and three geometric sums. Since $|G_X(\varphi)| \le \min(X, 1/(2\|\varphi\|))$ and $|K_H(\psi)| \le \min(H, 1/(2\|\psi\|))$, the terms that matter have $\|\varphi_1\|, \|\varphi_2\| \lesssim 1/X$ and $\|\theta_1' - \theta_2'\| \lesssim 1/H$: four Farey fractions with $\theta_1 \approx -\theta_1' \approx -\theta_2' \approx \theta_2$ to within $1/X$, i.e. two clusters of fractions $a/d$, $d \mid P$, around $\pm\alpha$ of width $1/X$, which forces denominators $d_1 d_1' \gtrsim X$ (a nonzero sum of two fractions is at least $1/(d_1 d_1')$). Around $\alpha = a/q$ with $q$ small the cluster is $\{(am + k)/(qm) : m \mid P/q,\ k \text{ small}\}$, with $\mu(qm) = \mu(q)\mu(m)$, so the Möbius signs of the four fractions and the sizes $1/(q^4 m_1 m_1' m_2 m_2')$ decide the sign of $\Delta$. This explains the measured facts without a free parameter: (i) the phase $e((\varphi_1 - \varphi_2)y)$ with $\|\varphi_1 - \varphi_2\| \sim 1/X$ decorrelates for $y \sim X$, which is the profile (intact to $x/4$, gone by $4x$–$16x$); (ii) a window centred at the symmetry point has $G_X$ replaced by a real, even sum, and all cross terms add with the opposite sign pattern (the doubling); (iii) the sum is over products of four Möbius weights on fractions whose denominators share the primes of $P$, so pinning one prime off its class shifts every fraction with that prime in its denominator and removes the coherence (non-additivity, 8); (iv) nothing depends on the prime 2 beyond the factor $\mu(2)/2$ (8f); (v) at $u = 2$ ($P$ the primes to $\sqrt{x}$) the clusters need $d_1 d_1' \gtrsim x$ with $d \mid P$ squarefree, so only products of at least two primes near $\sqrt{x}$ or several smaller ones contribute, which is why the deficit is small there (0.5 % of $D$) and larger at $u \approx 2.5$–3 where many more squarefree $d$ of size $\sqrt{x}$ to $x$ exist.

To compute $\Delta$ one restricts the quadruple sum to the clusters: enumerate the Farey fractions of $P$ in windows of width $1/X$ around each $\alpha = a/q$ for $q$ up to a bound, pair them, and sum. For $z = 128$ and $x = 2^{20}$ the number of fractions with $d \le x^2$ is already large, but the cluster structure (fixed $q$, $m$ running over divisors of $P/q$) makes it a sum over pairs of divisors, which is a sieve-type computation. This is the next step: an exact evaluation of $\Delta$ for one $(x, z)$ against the measured 1.06 % of $D$, then its size as a function of $u$ and the limit $u \to 2$ with $z = \sqrt{x}$.

### 8h. The deficit as a function of $z$ at $x = 2^{20}$, and a correction for $u < 2.3$ (rough17.py–rough21.py; data r17a/b.txt, r19a/b.txt)

$\Delta_D(z) = 100(e_{\mathrm{far}} - e_{\mathrm{pinned}})$ in % of $D$, 12 translates per $z$, two weightings of the pinned window (block density; Buchstab $1/\omega(\ln n/\ln z)$, which in the prime range $n < z^2$ is $1/\ln n$, i.e. $\Lambda$ up to a constant). Far windows: block weights (r17, r19) or constant weights (rough20/21; the two agree, 0.2422 against 0.2390 at $z = 1021$, 0.0601 against 0.0600 at $z = 128$).

| $z$ | 61 | 71 | 79 | 89 | 101 | 109 | 127 | 149 | 179 | 191 | 211 | 229 | 257 | 293 | 337 | 383 | 409 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $u$ | 3.37 | 3.25 | 3.17 | 3.09 | 3.00 | 2.96 | 2.86 | 2.77 | 2.67 | 2.64 | 2.59 | 2.55 | 2.50 | 2.44 | 2.38 | 2.33 | 2.31 |
| block | 0.32 | 0.47 | 0.69 | 0.76 | 0.88 | 1.18 | 1.11 | 1.27 | 1.36 | 1.52 | 1.47 | 1.20 | 1.07 | 0.82 | 0.48 | 0.44 | −0.02 |
| Buchstab | 0.04 | 0.36 | 0.63 | 0.77 | 0.84 | 1.21 | 1.09 | 1.19 | 1.31 | 1.46 | 1.31 | 1.05 | 0.96 | 0.58 | 0.56 | 0.49 | −0.02 |

(se 0.01–0.15; the full lists of 45 primes are in the data files.) For $2.3 \le u \le 3.4$ the two weightings agree: the deficit rises from 0.3 % of $D$ at $u = 3.4$ to a maximum of 1.2–1.5 % of $D$ at $u = 2.6$–2.9 ($z = 110$–210) and falls to zero at $u \approx 2.31$ ($z \approx 410$). Relative to the sieve's own energy it is 16–22 % for $u \ge 2.6$, then falls with $e_{\mathrm{far}}$ rising.

| $z$ | 433 | 503 | 541 | 613 | 709 | 769 | 887 | 953 | 1021 |
|---|---|---|---|---|---|---|---|---|---|
| $u$ | 2.28 | 2.23 | 2.20 | 2.16 | 2.11 | 2.09 | 2.04 | 2.02 | 2.00 |
| block | −0.01 | −0.28 | −0.75 | −0.92 | −0.53 | −1.23 | −0.81 | +0.12 | +0.74 |
| Buchstab, far block | −0.07 | −0.42 | −1.50 | −1.62 | −1.66 | −2.26 | −2.32 | −0.92 | −0.36 |
| Buchstab, far constant | | | −1.10 | | −1.39 | | −1.95 | | −0.03 |

For $u < 2.3$ the sign depends on the weighting: both give an excess of 0.5–2.3 % of $D$ for $2.04 \le u \le 2.2$, where the kink of the density at $n = z^2$ lies inside the window and neither normalisation follows the true local density; at $u = 2$ ($z = \sqrt{x}$, the kink at the window's end, the pattern = $\{1\} \cup$ primes in $(\sqrt{x}, x]$) the block weights give a deficit of 0.74 % of $D$ and the $\Lambda$-type weights $0.00 \pm 0.13$ against constant-weight translates. The block weights divide by the primes' own block counts, which removes part of their long-wavelength fluctuation but not that of the smooth far windows, so the block-weight value at $u = 2$ is biased low. **Correction to 8d–8e.** The $u = 2$ rows of 8d (0.4–0.8 % of $D$) and the 0.47 % of $D$ of 8e are block-weight results and are not confirmed with $\Lambda$-type weights: in this statistic the primes in $[1, x]$ ($\Lambda$ weights) have the same energy as generic $\sqrt{x}$-rough sets at $x = 2^{20}$ ($-0.03 \pm 0.13$ % of $D$). Whether the pinned-sieve deficit extends to $u = 2$ is open; the toy establishes it for $2.3 \le u \le 3.4$ only. The primes' $\varepsilon$ of 1.0–1.4 % of $D$ (X34, against the full singular series with the linear part fitted) is a different statistic and is not reproduced or refuted by this pipeline.

### 8i. A third normalisation: projecting out the smooth modes (rough22.py)

Instead of weights, constant (or $\Lambda$-type) weights everywhere and, per window, the least-squares removal of the modes $\mathrm{main}(h) \cdot t^k/(1 - t)$, $t = h/x$, $k = 0..5$, from $E(h)$ before squaring (a density profile $d_0(1 + g(n))$ changes the pair main term by $S(h)$ times a smooth function of $h$). The same operation on the pinned window and on the 12 far translates, $x = 2^{20}$ ($\Delta$ in % of $D$, far − pinned):

| $z$ | 64 | 128 | 257 | 409 | 541 | 709 | 887 | 1021 |
|---|---|---|---|---|---|---|---|---|
| $u$ | 3.33 | 2.86 | 2.50 | 2.31 | 2.20 | 2.11 | 2.04 | 2.00 |
| pinned, constant weights, projected | 0.30 | 1.14 | 0.95 | 0.05 | −0.80 | −0.18 | −0.04 | 1.61 |
| pinned, Buchstab weights, projected | 0.30 | 1.14 | 1.26 | 0.14 | −0.63 | −0.42 | −0.71 | 0.81 |
| primes, constant weights, projected | | | | | | | | 1.49 |
| primes, $\Lambda$ weights, projected | | | | | | | | 0.79 |

(se of the far mean 0.02–0.18.) For $u \ge 2.3$ the projection reproduces the weight methods (0.30, 1.14, 1.0–1.3, 0.1). For $2.04 \le u \le 2.2$ it leaves a small excess (−0.04 to −0.8) where the raw constant-weight energy is 10–20× the far value, so the result there is the residue of a large removal. At $u = 2$ the primes in $[1, x]$ come out 0.8 ($\Lambda$ weights) to 1.5 (constant weights) % of $D$ below the $\sqrt{x}$-rough translates, and the pinned toy 0.8–1.6 %; without projection the $\Lambda$-weighted primes gave $0.0 \pm 0.13$ (8h) and the block weights 0.5–0.7 (8d–8e). The spread between normalisations at $u = 2$ is about 1 % of $D$, the size of the effect, so this pipeline gives the primes' origin deficit only as "between 0 and 1.5 % of $D$", consistent with X34's 1.0–1.4 % but not a measurement of it. For $2.3 \le u \le 3.4$ all three normalisations agree to 0.1–0.3 % of $D$ and the toy's deficit curve of 8h stands.

### 8j. Robustness in $W$, and $x = 2^{22}$ (rough23.py, rough21.py)

Conditioning modulus ($x = 2^{20}$, $z = 128$, block weights, 12 translates; the singular-series tail starts after the largest prime of $W$): $W = 2$ (no conditioning, plain $S_z$ main term): $\Delta_D = 1.62 \pm 0.09$ % of $D$ (−24.4 % relative; $W = 6$ is identical to 5 digits since class 0 mod 3 is empty and classes 1, 2 are balanced); $W = 30$: $1.40 \pm 0.06$ (−21.8 %); $W = 210$: $1.18 \pm 0.04$ (−19.2 %); $W = 2310$: $1.04 \pm 0.04$ (−17.5 %); $W = 30030$: $0.92 \pm 0.03$ (−14.8 %). The deficit is present at every $W$, from 1.6 % of $D$ unconditioned to 0.9 % at $W = 30030$, and shrinks slowly as more primes are conditioned away (each conditioned prime removes the modes with that prime in the denominator, 8g), 6–10 sd1 below the translates in all four cases.

$x = 2^{22}$, Buchstab-weighted pinned window against constant-weight translates (12): $u = 2.93$ ($z = 181$): $+1.56 \pm 0.04$ % of $D$; $u = 2.50$ ($z = 445$): $+1.14 \pm 0.06$; $u = 2.20$ ($z = 1024$): $-0.81 \pm 0.11$; $u = 2.10$ ($z = 1448$): $-1.98 \pm 0.17$; $u = 2.00$ ($z = 2048$): $+0.29 \pm 0.16$. Same picture as at $2^{20}$: a deficit of 1.1–1.6 % of $D$ for $u = 2.5$–2.9, an excess in the kink zone 2.04–2.2 (not trusted), and at $u = 2$ a value between 0 and 0.3 % of $D$ with $\Lambda$-type weights.

Projection method (8i) at $x = 2^{22}$, 12 translates: $u = 2.93$: pinned 1.55 (constant weights) / 1.57 (Buchstab); $u = 2.50$: 1.07 / 1.62; $u = 2.00$: pinned 1.17 / 0.62, primes 1.11 (constant) / 0.63 ($\Lambda$) % of $D$. So at $u = 2$ the projected statistic gives 0.6–1.2 % of $D$ at $2^{22}$ and 0.8–1.6 at $2^{20}$, the unprojected $\Lambda$-weighted one 0.0–0.3, block weights 0.4–0.8. Summary for the primes' case in this pipeline: 0 to 1.6 % of $D$, normalisation-dependent; for $u \ge 2.3$: 1.1–1.6 % of $D$ at $u = 2.5$–2.9 at both $x$, agreed by all normalisations.

### 8k. The deficit curve at three $x$, and the lag range (rough17.py at $2^{18}$ and $2^{22}$: r17_x18.txt, r17_x22.txt; rough24.py)

Block weights, 10–12 translates, $\Delta_D$ in % of $D$ (relative deficit in brackets):

| $x = 2^{18}$ | $z$ | 29 | 37 | 47 | 59 | 73 | 89 | 109 | 127 | 149 | 179 | 211 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| | $u$ | 3.71 | 3.46 | 3.24 | 3.06 | 2.91 | 2.78 | 2.66 | 2.58 | 2.49 | 2.41 | 2.33 |
| | $\Delta_D$ | 0.08 | 0.22 | 0.48 | 0.69 | 1.13 | 1.17 | 0.69 | 0.03 | −0.56 | −1.43 | −1.65 |
| | rel | −13 | −18 | −20 | −21 | −22 | −18 | −8 | 0 | +5 | +12 | +12 |

| $x = 2^{22}$ | $z$ | 89 | 109 | 127 | 157 | 199 | 257 | 331 | 421 | 541 | 701 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| | $u$ | 3.40 | 3.25 | 3.15 | 3.02 | 2.88 | 2.75 | 2.63 | 2.52 | 2.42 | 2.33 |
| | $\Delta_D$ | 0.57 | 0.77 | 0.89 | 1.25 | 1.75 | 2.00 | 2.03 | 1.77 | 1.22 | 0.27 |
| | rel | −24 | −23 | −24 | −25 | −25 | −23 | −19 | −14 | −9 | −2 |

With 8h ($x = 2^{20}$): the maximum is 1.17 % of $D$ at $u \approx 2.8$–2.9 ($2^{18}$), 1.5 at $u \approx 2.6$–2.9 ($2^{20}$), 2.0 at $u \approx 2.6$–2.75 ($2^{22}$): it grows with $x$, by a factor 1.3 per two octaves ($\propto x^{0.19}$ or $\propto \ln^2 x$; three points cannot tell). The relative deficit at the maximum is 22–25 % at all three $x$. The zero crossing moves down in $u$ with $x$: 2.58, 2.31, $\le 2.33$, and the excess beyond it is the kink zone ($z^2/x = 6$ % at $2^{18}$, $z = 127$; the block weights fail earlier in $u$ at smaller $x$). Between $u = 2.3$ and the maximum the curve is the solid part; above the maximum the deficit falls with $u$ roughly as $e_{\mathrm{far}}$ does (the relative deficit stays 20–25 %), i.e. there the deficit is a fixed fraction of the sieve's own energy, and it is the sieve's energy that vanishes as $u$ grows.

Lag range ($x = 2^{20}$, $z = 128$, block weights): $H = x/2$: $\Delta_D = 1.04 \pm 0.04$ (−17.5 %); $x/4$: $1.12 \pm 0.03$ (−20.3 %); $x/8$: $1.08 \pm 0.03$ (−20.4 %); $x/16$: $0.91 \pm 0.03$ (−17.4 %). In units of $D$ the deficit is independent of the lag range to 10–20 %: it is spread over $h$ in proportion to $D$, as 8b's bins showed.

At fixed $u = 3.24$ the relative deficit over $x$ (block weights, 12 translates): $2^{16}$ ($z = 31$): +4 ± 3 % (none; two blocks of $2^{15}$ and $e = 0.02$); $2^{18}$ (47): −20 %; $2^{20}$ (73): −18 %; $2^{22}$ (109): −23 %; $2^{23}$ (137): −25 % ($\Delta_D = 0.84 \pm 0.02$ % of $D$). With the projection method (rough22.py, constant weights, $K = 5$) the small $x$ show it too: $2^{16}$: $\Delta_D = 0.40$, 0.88, 1.11 % of $D$ at $u = 3.23$, 2.95, 2.79 (−21, −23, −22 % relative); $2^{17}$: 0.29, 0.89, 0.99 at $u = 3.26$, 2.97, 2.83 (−16, −23, −20 %). So the block-weight failure at $2^{16}$ (two blocks) hid it, and the relative deficit at $u \approx 2.8$–3.2 is 20–25 % from $2^{16}$ to $2^{23}$ with no clear $x$ trend.

Projection in the kink zone. At $x = 2^{18}$ the projection method ($K = 5$) removes the block-weight excess entirely: $\Delta_D = 1.43$, 1.15, 1.33, 0.99, 0.65, 0.58 % of $D$ at $u = 2.66$, 2.58, 2.49, 2.41, 2.33, 2.25 ($z = 109 \dots 256$), i.e. the deficit continues smoothly down to $u = 2.25$ there. At $x = 2^{20}$ it does not: with $K = 5$, 8 and 12 (identical to 0.02) the zone $u = 2.04$–2.20 gives −0.6 to +0.06 % of $D$ (constant weights) and −0.4 to −0.7 (Buchstab), while $u = 2.31$ gives +0.06/+0.12 and $u = 2.00$ (no kink inside) +1.7/+0.8. The main-term correction from a kink of the density at $z^2$ inside the window is not a smooth function of $h$, so no polynomial projection handles it; the zone $2.0 < u < 2.3$ stays unmeasured at $x \ge 2^{20}$.

Maximum at $x = 2^{23}$ (block weights): $\Delta_D = 1.81$, 1.99, 2.01 % of $D$ at $u = 2.86$, 2.78, 2.71 ($z = 263$, 307, 359), −25 % relative. Maxima over $x$: about 1.1 ($2^{16}$, projected), 1.0 ($2^{17}$), 1.4 ($2^{18}$), 1.5 ($2^{20}$), 2.0 ($2^{22}$), 2.0 ($2^{23}$) % of $D$: a slow growth, consistent with $\propto \ln x$ and with flattening.

Two-class symmetric sieve across $z$ (rough9.py, $x = 2^{20}$, 10 realisations, $\{a, -a\}$ against random $\{a, b\}$): A/B = 0.868, 0.914, 0.937, 0.969, 0.992 at $z = 32$, 64, 128, 256, 512; in units of $D$: $\Delta_D = 0.63$, 1.46, 2.07, 1.46, 0.50 % of $D$ (se 0.1–0.3). Same shape as the one-class curve, maximum 2.1 % of $D$ at $z = 128$ and vanishing by $z = 512$; $\{0, a\}$ against random stays within ±5 %.

Two-class symmetric sieve (8c) in these units: $\Delta_D = 1.46$ % of $D$ ($z = 64$) and 2.07 ($z = 128$) at $x = 2^{20}$, larger than the one-class pinned sieve at the same $z$ (0.31, 1.07).

### 8l. The Fourier decomposition of 8g, computed on the periodic toy (rough25.py)

For the periodic pattern (period $Q = 2\prod p$), constant weights and the exact periodic main term, $E_y(h) = \sum_{m \ne 0} e(m(y+1)/Q) G_{X-h}(m/Q) T_m(h)$ with $T_m(h) = \sum_k \hat{s}(k) \hat{s}(m-k) e((m-k)h/Q)$, and $\sum_h E_y(h)^2 = \sum_{m_1, m_2} e((m_1 - m_2)(y+1)/Q) M(m_1, m_2)$, $M = V V^{H}$, $V_m(h) = G_{X-h}(m/Q) T_m(h)$. The mean over $y$ is the diagonal $\sum_m M(m, m)$; the origin deficit is the off-diagonal sum at $y = 0$. Here $m/Q$ is the pair frequency $\varphi$ of 8g, so $|m| \le m_{\max}$ means $\|\varphi\| \le (m_{\max}/Q)$, and $\|\varphi\| \le 1/X$ is $|m| \le Q/X$.

$z = 13$, $X = 4096$, $Q = 30030$ ($Q/X = 7.3$): direct energy at $y = 0$ is 2899, the mean over 6006 windows 3809 (sd 944), $\Delta_{\mathrm{direct}} = -909$ (−23.9 % in this raw statistic). Truncated sums, as fractions of the exact values:

| $m_{\max}$ | 5 | 10 | 20 | 40 | 80 | 160 | 320 | 640 |
|---|---|---|---|---|---|---|---|---|
| $\Vert\varphi\Vert X \le$ | 0.7 | 1.4 | 2.7 | 5.5 | 11 | 22 | 44 | 87 |
| diagonal / mean energy | 0.25 | 0.35 | 0.52 | 0.64 | 0.74 | 0.83 | 0.89 | 0.93 |
| off-diagonal / $\Delta_{\mathrm{direct}}$ | 0.38 | 0.18 | 0.24 | 0.44 | 0.44 | 0.83 | 0.72 | 0.96 |
| $y = 0$ energy / $E_0$ | 0.20 | 0.40 | 0.61 | 0.70 | 0.84 | 0.84 | 0.94 | 0.91 |

The identity is confirmed numerically (all three columns tend to 1). The claim of 8g that the deficit sits in clusters of width $1/X$ is wrong: the off-diagonal sum converges no faster than the diagonal, and both need $\|\varphi\|$ up to $\sim 50/X$ for 90 %. The deficit has the same frequency content as the energy itself; it is a coherence between pair frequencies across the whole spectrum of the window (the tail of $G_{X-h}$ is $1/\varphi$), not a low-frequency effect. 8g's qualitative points (i)–(v) stand only as far as they do not use the cluster restriction. The decay of the deficit with the shift $y$ (profile, 8b) must then come from the phases $e((m_1 - m_2)y/Q)$ averaging out over the broad set of $(m_1, m_2)$ pairs with weight $M$, which is a statement about the shape of $M$, not about small $\varphi$.

### 8m. A large part of the deficit is the interference of mirror frequencies (rough25.py, continued)

Within $|m| \le 640$ at $z = 13$, $X = 4096$ (which captures 96 % of $\Delta_{\mathrm{direct}}$), the 1,280 mirror pairs $(m, -m)$ out of 1.6 million off-diagonal pairs carry 52 % of the deficit; the pairs with $|m_1 + m_2| \le 2$ carry 63 %, and the share then stays at 0.60–0.66 up to $|m_1 + m_2| \le 32$. Bands $|m_1 - m_2| \le b$ grow slowly and irregularly (0.04, −0.14, −0.12, 0.19, 0.36, 0.64, 0.28, 0.62, 0.81, 0.92 for $b = 1 \dots 512$). At $z = 17$, $X = 8192$, the computed range $|m| \le 640$ ($\|\varphi\| X \le 10$) captures 49 % of $\Delta_{\mathrm{direct}}$, of which the mirror pairs are 31 points, i.e. 63 % of what is captured.

For an even real pattern $\hat{s}(-k) = \hat{s}(k)$, so $T_{-m} = \overline{T_m}$ and $V_{-m}(h) = \overline{V_m(h)}$ (checked numerically). The mirror contribution is therefore the one-dimensional sum

$$\Delta_{\mathrm{mirror}}(y) = 2 \operatorname{Re} \sum_{m > 0} e(2m(y+1)/Q) \sum_h V_m(h)^2,$$

which averages to zero over $y$, and is negative at $y = 0$ because the phases of $V_m(h) = G_{X-h}(m/Q) T_m(h)$ (the geometric sum carries $e(\pi m(X-h-1)/Q)$) make $\sum_h V_m(h)^2$ point away from the positive axis. This is the quantitative form of the symmetry statement of 8c–8d: at the symmetry point the component at pair frequency $\varphi$ and the one at $-\varphi$ are complex conjugates and interfere; anywhere else the relative phase $e(2\varphi y)$ turns and the interference averages out. The other half of the deficit sits in pairs $(m_1, m_2)$ with $m_1 + m_2 \ne 0$ and is not yet characterised. Shift profile of the mirror term in the $z = 13$ toy ($/\Delta_{\mathrm{direct}}$) at $y = 0$, $X/8$, $X/4$, $X/2$, $X$, $2X$, $4X$: +0.52, −0.05, +0.28, −0.60, +0.33, +0.52, +0.22, against the direct $\Delta(y)/\Delta_{\mathrm{direct}} = +1.00$, −0.47, +0.78, −0.20, +0.45, +1.09, +0.41: in this small toy ($Q = 7.3X$, window-to-window sd 25 %) neither is the smooth profile of the big toy, and the mirror term follows the direct value only in sign at four of seven points. Its frequency content is as broad as the rest ($m \le 5$, 10, 20, 40, 80, 160, 320, 640: 0.37, 0.06, 0.16, 0.19, 0.31, 0.48, 0.50, 0.52 of $\Delta_{\mathrm{direct}}$). At other window lengths in the same toy the mirror share is not stable: $X = 1024$ ($u = 2.7$): mirror pairs 1.00 of $\Delta_{\mathrm{direct}}$ while all off-diagonal pairs within $|m| \le 640$ give 0.29 (the non-mirror pairs then contribute with the opposite sign, and the truncation overshoots, 1.06 of $E_0$); $X = 2048$ ($u = 2.97$): mirror 0.35, all off-diagonal 0.70; $X = 4096$: 0.52 and 0.96. So the mirror pairs carry a large but variable part, a third to all, of the deficit in these small toys; a cleaner measurement needs a box with $Q \gg X$ and the $z$-rough pattern of the big toy (next step).

### 8n. A box is not a period: the fold artefact (rough26.py), and convergence in the frequency cut (rough27.py)

Attempt to run the decomposition on the big toy's pattern in a box: the $z$-rough numbers on $[0, Y)$ extended evenly to a circle of length $2Y$ ($z = 23$, $X = 2^{13}$, $Y = 2^{19}$). The windows centred at the fold $Y$ have 450 times the far energy: pairs across the fold, $(Y - j, Y + k)$, are pairs $(Y - j, Y - k)$ of the original pattern at lag $j - k$, with singular series $S(j - k)$ instead of $S(j + k)$, so $E(h) \approx h d^2 (\bar{S} - S(h))$ grows with $h$ and $\sum_h E^2$ is of order $d^4 \sum h^2 \sim 10^7$. The fold at 0 has no such term: pairs across 0 are Goldbach pairs $(a, h - a)$, whose series is $S(h)$. So the symmetry that matters is a symmetry of the sieve (every class $c \mapsto -c$, i.e. $c = 0$, or the pair $\{a, -a\}$), not of the pattern alone; a mirror of the pattern about a point that is not a symmetry of the classes produces a large excess, not a deficit. The circle mean in such a box is useless (dominated by the fold windows); the decomposition needs the natural period $Q = 2\prod p$.

Natural period, $z = 17$ ($Q = 510510$), $X = 4096$ ($u = 2.93$, $Q/X = 125$), $|m| \le 1280$ ($\|\varphi\| X \le 10$): $\Delta_{\mathrm{direct}} = -31.9$ % (raw statistic); captured: diagonal 0.82 of the mean, $y = 0$ total 1.08 of $E_0$ (overshoot), off-diagonal 0.28 of $\Delta$, mirror pairs 0.40 of $\Delta$. The sums converge slowly in the frequency cut (the window's spectrum has a $1/\varphi$ tail), so the share of the mirror pairs is not determined by cuts at $\|\varphi\| X \le 10$–20. rough27.py streams the sums to larger cuts without the matrix ($y = 0$ energy $= \sum_h |\sum_m e(m/Q) V_m(h)|^2$).

Complete sums at $z = 13$ (rough27.py, $|m| \le 10240$ of $Q/2 = 15015$; diagonal 0.99 of the mean): the mirror pairs carry 1.04 of $\Delta$ at $X = 1024$ ($u = 2.70$), 0.37 at $X = 2048$ ($u = 2.97$), 0.58 at $X = 4096$ ($u = 3.24$); the full off-diagonal sum at the same cut is 0.73, 0.96, 1.10 of $\Delta$ (the residual is the truncation and the $1/\varphi$ tail). At $z = 17$, $X = 8192$, $|m| \le 1280$ ($\|\varphi\| X \le 20.5$): 0.70 of $\Delta$ captured, mirror pairs 0.30 of $\Delta$, pairs with $|m_1 + m_2| \le 2$ 0.36. So the exact mirror share varies between a third and all of the deficit from toy to toy; the mirror interference is a large part of the mechanism but not the whole of it, and the remainder sits in pairs $(m_1, m_2)$ near but not on the anti-diagonal.

Anti-diagonal bands at $z = 13$, $X = 4096$, $|m| \le 640$ ($B(d)$ = the $y = 0$ contribution of the pairs with $m_1 + m_2 = d$, $/\Delta_{\mathrm{direct}}$): $d = 0$: 0.520; ±1: 0.007 each; ±2: 0.049; ±3: −0.001; ±4: 0.015; ±6: −0.005; ±8: 0.005; ±12: 0.002; ±16: −0.028; 24: −0.019; 32: −0.011; 64: −0.012. Cumulative over $|d| \le 0$, 1, 2, 4, 8, 16, 32, 64: 0.52, 0.53, 0.63, 0.66, 0.60, 0.64, 0.61, 0.88. The deficit is concentrated on the anti-diagonal (exact mirror pairs) with a thin, slowly accumulating remainder at large $|d|$; odd $d$ contribute nothing (the pattern lives on odd $n$).

### 8o. The mirror term is a positive-definite function of the window centre (rough25.py, last block)

For an even real pattern, $\hat{s}(k) = \hat{s}(-k) \in \mathbb{R}$, the substitution $k \to m - k$ in $T_m(h) = \sum_k \hat{s}(k) \hat{s}(m-k) e((m-k)h/Q)$ gives $T_m(h) = e(mh/2Q) \tau_m(h)$ with $\tau_m(h) = \sum_k \hat{s}(k) \hat{s}(m-k) \cos(2\pi(k - m/2)h/Q)$ real. The geometric sum has $G_L(\varphi)^2 = e(\varphi(L-1)) |G_L(\varphi)|^2$. Hence, with $L = X - h$,

$$V_m(h)^2 = e(m(X-1)/Q) |G_{X-h}(m/Q)|^2 \tau_m(h)^2,$$

so $\sum_h V_m(h)^2 = e(m(X-1)/Q) R_m$ with $R_m = \sum_h |G_{X-h}(m/Q)|^2 \tau_m(h)^2 \ge 0$ (proved; checked: the imaginary part is $5 \cdot 10^{-13}$ of $|S2_m|$ and $R_m \ge 0$ for every $m \le 640$ at $z = 13$, $X = 4096$; the formula reproduces the mirror term −472.895 exactly). With the window centre $c = y + (X+1)/2$ measured from the symmetry point, the mirror part of the energy of the window is

$$\Delta_{\mathrm{mirror}}(c) = 2 \sum_{m>0} R_m \cos(4\pi m c/Q),$$

a cosine series with non-negative coefficients: a positive-definite function of the window centre, maximal when the window is centred on the symmetry point ($c = 0$: $3.9 |\Delta|$ of excess in the $z = 13$ toy, the doubling of 8b and more), zero on average over $c$, and equal to the ray's mirror deficit at $c = X/2$ ($0.52\, \Delta$, i.e. negative). For a box without the sieve weights ($\tau \equiv 1$) the series is $\sum_h Q (X - h - |2c|)_+$: a triangle that vanishes for $|2c| \ge X - h$, so exactly zero on the ray $c = (X+1)/2$ for every $h$; the sieve's two-point spectral weight $\tau_m(h)^2$ smooths the triangle and the ray sits in its first negative side lobe. At other centres in the small toy: $c/X = 0.25$: $+0.28\, \Delta$, 0.75: +0.28, 1: −0.60, 1.5: +0.32, 2: −0.97, 3: −0.67, 4: −0.51 (oscillating because $Q = 7.3 X$).

So, for the mirror part (a third to all of the deficit in the toys of 8n), the mechanism is now explicit: the window's pair-correlation discrepancy at frequency $\varphi$ and at $-\varphi$ are complex conjugates up to the phase $e(2\varphi c)$ of the window centre; their interference is a positive-definite cosine series in $c$; it is positive for a window centred on the symmetry point and negative for a window that starts there. Status: the identity is proved and checked; the sign of the side lobe at $c = X/2$ and the size of $R_m$ are computed, not derived; the non-mirror remainder (pairs with $m_1 + m_2 \ne 0$, thin and spread) is open.

Streaming sums at $z = 17$, $X = 4096$ (rough27.py): at $|m| \le 2560$, 5120, 10240 ($\|\varphi\| X \le 20$, 41, 82) the diagonal is 0.89, 0.93, 0.95 of the mean, the $y = 0$ total 0.99, 1.09, 0.97 of $E_0$, the off-diagonal 0.68, 0.58, 0.91 of $\Delta$, and the mirror pairs 0.50, 0.49, 0.50 of $\Delta$: the mirror share is stable at one half once $\|\varphi\| X \ge 20$. Mirror shares so far: 1.04, 0.37, 0.58 ($z = 13$; $X = 1024$, 2048, 4096), 0.50 ($z = 17$, $X = 4096$). The phase identity holds at $z = 17$ too ($4 \cdot 10^{-12}$, $R_m \ge 0$); there the centred window has $-2.35\, \Delta$ (excess) and the ray $+0.42\, \Delta$ from the mirror term.

Exact representation (proved, one line from 8o). Since $V_m(h) = e(m(X-1)/2Q) w_m(h)$ with $w_m(h) = |G_{X-h}(m/Q)| \tau_m(h)$ real and $w_{-m} = w_m$, the discrepancy of the window centred at $c$ is, for every lag $h$,

$$E_c(h) = 2 \sum_{m > 0} w_m(h) \cos(2\pi m c/Q),$$

an even cosine series in the centre $c$ with real coefficients; its mean square over $c$ is $2 \sum_m w_m(h)^2$, its value at $c = 0$ is $2 \sum_m w_m(h)$ (the doubling), and the ray is $c = (X+1)/2$. The energy $\sum_h E_c(h)^2$ splits into the mirror part $\sum_h \sum_m 2w_m^2(1 + \cos(4\pi mc/Q))$ and the cross part $\sum_h \sum_{m \ne m'} 2 w_m w_{m'}[\cos(2\pi(m-m')c/Q) + \cos(2\pi(m+m')c/Q)]$. The deficit is the statement that these cosine series, at $c = X/2$, are systematically below their rms, which must come from the structure of $w_m(h)$ (products of Ramanujan sums $\mu(d)/d$ through $\tau_m(h)$ and the window kernel $|G|$); that is where the derivation now stands.

Coefficients ($z = 13$, $X = 4096$, $|m| \le 640$). The $w_m(h)$ are real to $2 \cdot 10^{-13}$, with balanced signs (half positive; the positive share of $\sum|w|$ is 0.34 for $m \le 5$, 0.46 for $m \le 20$, 0.49 overall). A per-lag normalised view, the mean over lags of $(E_c(h)/\mathrm{rms}_h)^2$ with $\mathrm{rms}_h^2$ the mean square of $E_c(h)$ over all centres, must be restricted to even $h$: for odd $h$ the discrepancy is identically zero and the ratio is rounding noise (first versions of the next paragraphs averaged over all lags and were wrong; they are replaced here).
At $z = 17$, $X = 4096$, streamed to $|m| \le 10240$ ($\|\varphi\| X \le 82$, even lags; rough28.py): centred 2.64, $c = X/8$: 1.98, $X/4$: 1.68, $3X/8$: 0.72, ray $X/2$: 0.71, $3X/4$: 0.86, $X$: 1.27, $2X$: 1.19, $4X$: 0.86, $8X$: 0.94, $16X$: 0.98. The ray's per-lag deficit is 29 % (sum-based 32 %), the centred window's excess 164 %, the far positions are within 6 % of generic: with $Q = 125 X$ this toy does have a generic region, and the near-origin dip is confined to $c \lesssim X$.

Exact per-lag profiles at $z = 13$ (rough28.py, complete sums $|m| \le Q/2$, even lags; mean of $(E_c(h)/\mathrm{rms}_h)^2$, the average over all centres being 1): $X = 4096$: centred 1.61, $c = X/8$: 1.12, $X/4$: 0.93, $3X/8$: 0.61, ray $X/2$: 0.76, $3X/4$: 0.84, $X$: 1.10, $2X$: 1.32, $4X$: 0.94, $8X$: 1.05, $16X$: 0.98. The ray's per-lag deficit (24 %) equals the sum-based $\Delta_{\mathrm{direct}}$ (−24 %), the centred window's per-lag excess is 61 % (sum-based 85 %); beyond the ray the values scatter between 0.6 and 1.3 ($Q = 7.3 X$, no centre generic).

Big toy, per lag (rough29.py, $x = 2^{20}$, $z = 128$, block weights, 16 translates, even lags; $r(h) = E(h)^2/\text{mean over translates of } E(h)^2$): the ray has $\mathrm{mean}_h\, r = 0.94$ (quarters of $h$: 0.91, 0.92, 0.96, 0.97) against the sum-based 0.81; the centred window 2.20 (2.11, 2.16, 2.15, 2.38; sum-based 1.90); a translate as control 0.97. The unweighted per-lag deficit of the ray is only 6 % while the variance-weighted one is 19 %: the deficit is concentrated in the lags of large generic variance, i.e. the $h$ with many small prime factors (large $S(h)$), in line with the lower class ratio $r_3$ of the pinned window (0.73 against 0.83, 8b). The centred excess, by contrast, is uniform over lags. By residue class of the lag (sum-based within the class, even lags, same run): $3 \mid h$: ray 0.754, centred 1.83, control 0.99; $3 \nmid h$: 0.853, 1.95, 0.95; $15 \mid h$: 0.755, 1.76, 0.96; $\gcd(h, 105) = 1$: 0.852, 1.96, 0.96. The deficit is 25 % in the lags divisible by 3 and 15 % in the others, so relative to its own translates the pinned window loses most in the lags with the largest singular series; this is the class dependence that section 5 could not see against density-matched random sieves (it compared the ratio itself, not the deficit). At $x = 2^{22}$, $z = 256$ (12 translates) the split is weaker: $3 \mid h$ 0.749, $3 \nmid h$ 0.782, $15 \mid h$ 0.736, $\gcd(h, 105) = 1$ 0.794 (controls 0.98–0.99), while the gap between the unweighted per-lag mean (0.93) and the variance-weighted sum (0.77) is as large as at $2^{20}$ (0.94 against 0.81): the deficit is carried by the lags of large generic variance, of which the residue class of $h$ is only one part.
Fine profile in the window centre (rough28b.py, exact, $z = 13$, even lags, $c$ from 0 to $2X$ in steps of $X/16$). $X = 4096$: 1.61, 1.32, 1.11, 0.66, 0.93, 1.00, 0.60, 0.68, **0.78** (ray), 1.03, 1.11, 1.29, 0.84, 0.90, 0.90, 0.99, 1.10, 0.86, 0.93, 0.64, 0.85, 0.86, 0.95, 0.86, 0.87, 0.92, 1.03, 1.13, 0.84, 0.63, 0.75, 0.93, 1.32. $X = 2048$: 2.08, 1.39, 1.05, 1.84, 0.99, 1.00, 0.63, 0.79, **0.70**, 1.06, 0.90, 0.89, 0.66, 1.06, 0.94, 1.19, 0.79, 1.28, 1.23, 1.07, 0.91, 1.18, 0.89, 0.83, 0.82, 0.62, 0.90, 0.83, 1.20, 1.42, 0.76, 1.33, 0.92. A peak of height 1.6–2.1 at the symmetry point, gone within $c \approx X/4$, and beyond it scatter of ±30 % around 0.9 with the ray and its neighbours at 0.6–0.8; the small toy cannot give the shape of the profile beyond the peak.


### 8p. A selection artefact caught, and the mild dependence of the deficit on $S(h)$ (rough29.py, last blocks)

First version (withdrawn). Within the band $x/8 < h \le x/4$ the even lags were split into quartiles of the generic variance $m_2(h)$, the mean of $E(h)^2$ over 16 translates; the pinned window gave ray/translates 1.30, 0.93, 0.76, 0.57 by quartile and the centred window 3.09, 2.18, 1.82, 1.33 ($x = 2^{20}$, $z = 128$; 1.36, 0.92, 0.73, 0.55 and 3.26, 2.18, 1.75, 1.30 at $x = 2^{22}$, $z = 256$), which was read as "the pinned window's discrepancy is blind to the arithmetic of the lag". That reading was wrong: $m_2(h)$ from 16 samples of a heavy-tailed $E(h)^2$ has a relative error of about 35 %, so quartiles of $m_2$ select on noise, and any window not in the average shows the same pattern. Four fresh translates: 1.55–1.65, 1.09–1.17, 0.92–0.99, 0.75–0.78. The one translate used as control earlier was inside the average and therefore flat (0.97). Shifted windows of the pinned pattern at $k = 0.125, \dots, 64$ showed the pattern too, which should have given it away at once.

Corrected version, quartiles by the deterministic full singular series $S(h)$ ($p \ge 3$; quartile means 0.66, 0.72, 1.08, 1.59), $x = 2^{20}$, $z = 128$, 16 translates for $m_2$, fresh translates as control:

| quartile of $S(h)$ | 1 (smallest) | 2 | 3 | 4 (largest) |
|---|---|---|---|---|
| ray $[1, x]$ | 0.831 | 0.831 | 0.789 | 0.732 |
| centred | 1.943 | 1.941 | 1.846 | 1.772 |
| fresh translates (4) | 0.95–1.02 | 0.96–1.04 | 0.97–1.01 | 0.97–1.05 |
| $k = 1/4$ | 0.809 | 0.781 | 0.759 | 0.759 |
| $k = 1$ | 0.914 | 0.898 | 0.875 | 0.818 |
| $k = 4$ | 1.079 | 1.082 | 1.061 | 0.961 |
| $k = 64$ | 1.058 | 1.064 | 1.056 | 1.045 |

At $x = 2^{22}$, $z = 256$ the same: ray 0.802, 0.785, 0.751, 0.738; centred 1.911, 1.876, 1.787, 1.757; fresh translates 0.96–1.05. What remains is a mild trend: the deficit grows from 17–20 % at the smallest singular series to 26–27 % at the largest (the class split of 8o, 15 % against 25 % for $3 \nmid h$ and $3 \mid h$, is the same fact), and the centred excess shrinks slightly with $S(h)$. Lesson for the method: never bin by a noisy estimate and then test a new object in those bins; bin by a deterministic quantity, and use a control that is not part of the estimate.

### 8q. Which primes carry it: partial pinning gives an excess (rough30.py)

$x = 2^{20}$, $z = 128$, origin window, block weights, 10 realisations of the random classes for the primes not pinned ($e$; against the all-random mean $0.0596 \pm 0.0006$; all pinned 0.0490, −17.8 %): pinned $p \le 11$ only (inside $W$): +0.1 %; $p \le 31$: +0.7 %; $p > 31$: +13.7 %; $p > 61$: +1.8 %; $13 \le p \le 61$: +6.7 %; all but 13: +29.0 %; all but 127: −17.8 % (identical to all pinned); all but 13 and 127: +17.9 %. The deficit needs every prime from 13 to about 61 pinned at once; a partially pinned pattern is not generic but has more energy than a random one (up to +29 % when all but 13 are pinned). Reading: with mixed classes the pattern's symmetry point moves to a random position mod $P$, so the origin is a generic position for the symmetry, yet a subset of the lattices is still anchored at 0; an anchored subset without the full symmetry produces an excess, in line with the single-prime responses of 8 (moving 13, 17 or 19 off 0 puts the energy above the random mean) and unlike the two-class $\{0, a\}$ sieve of 8c (no effect), where only one class per prime was anchored. The excess of partial pinning is as unexplained as the deficit of full pinning and is part of the same function on the torus of class vectors. Its profile differs (rough31.py, all but 13 pinned, 8 realisations, against random classes at the same shift $k$): ratio 1.30 at $k = 0$, 1.27 at $k = 1/4$, 0.99 at $k = 1$, 0.98 at $k = 4$, 0.99 at 16, 0.98 at 64, while the full-pinning deficit at the same shifts is 0.82, 0.77, 0.86, 1.02, 1.01, 1.02. The excess of an anchored subset is gone by one window length; the deficit of the full symmetry lasts to two or three. Two effects of different range, the short one positive and local to the anchor, the long one negative and tied to the symmetry.

At $x = 2^{22}$, $z = 256$ (rough30.py, 10 realisations; all-random $0.0838 \pm 0.0007$, all pinned 0.0641, −23.5 %) the excess is much larger: $p \le 11$: −0.3 %; $p \le 31$: −0.9 %; $p > 31$: +131 % (± 25); $p > 61$: +7.6 %; $13 \le p \le 61$: −0.3 %; all but 13: +108 % (± 0.7); all but 127: −22.4 %; all but 13 and 127: +98.5 %. Its profile (rough31.py, 5 realisations): all-but-13/random 2.09 at $k = 0$, 1.48 at $k = 1$, 0.95 at $k = 4$ (full pinning 0.77, 0.85, 0.90). From $2^{20}$ to $2^{22}$ the excess grows from +30 % to +108 % and its range from under one window length to between one and four, while the full-pinning deficit grows from 18 % to 24 %. The all-but-13 pattern has its symmetry point at the solution of $n \equiv 0 \pmod{P/13}$, $n \equiv c/2 \pmod{13}$, which is far from 0 mod $P$ but close to 0 modulo every prime except 13: the window starts next to a point that is a symmetry point for all lattices but one. Open: whether the excess is a property of the four-point energy (an anchored but asymmetric Möbius sum of lattice errors adding coherently with the same sign) or an artefact of the block-density weights on a pattern whose local density near 0 differs from its mean (the kink at $z^2 = 2^{16}$ lies inside the first two blocks at $2^{22}$, but the all-pinned comparison has the same kink and shows a deficit; the projection method of rough22 on this pattern is the check to run first). Artefact check with the projection method (rough33.py: constant weights, $K$ smooth modes removed, same three patterns, 4–6 realisations): at $2^{20}$, $z = 128$, $K = 4$: all pinned/random 0.80, all-but-13/random 1.28 ($K = 8$: 0.80, 1.28; $K = 2$: 0.92, 1.31; $K = 0$: 1.38, 1.53, the gradient not removed); at $2^{22}$, $z = 256$, $K = 4$: 0.780, 2.119 ($K = 2$: 0.99, 2.20). Block weights gave 0.82, 1.30 and 0.77, 2.09. The excess is not a weighting artefact. Status: computed at two $(x, z)$ with two normalisations, growing with $x$, unexplained; the next derivation target, together with the deficit: the energy of a window anchored at a point that is a symmetry point of all lattices but one.

The excess as a function of the one prime left out (rough34.py, $x = 2^{20}$, $z = 128$, block weights, 6 random classes per prime; all pinned/random 0.81): $p = 13$: 1.29; 17: 1.08; 19: 1.09; 23: 0.97; 29: 0.91; 31: 0.91; 37: 0.88; 43: 0.86; 53: 0.84; 61: 0.85; 71: 0.83; 89: 0.81; 113: 0.80; 127: 0.81. A smooth function of $p$: the lattice of 13 moved off the anchor turns the 19 % deficit into a 29 % excess, 17 and 19 into an 8–9 % excess, 23 cancels it, and from 29 upward the deficit returns gradually, complete by $p \approx 89$. The scale of the crossover ($p \approx 23$ at $z = 128$, $x = 2^{20}$) is a second number for a derivation to reproduce.

Scaling at fixed $u = 2.86$ (rough35.py, block weights, 6 realisations; $x = 2^{18}, 2^{19}, 2^{20}, 2^{21}, 2^{22}$ with $z = 79, 101, 128, 163, 211$): all pinned/random 0.79, 0.86, 0.81, 0.75, 0.76; all-but-13/random 1.05, 1.14, 1.29, 1.51, 2.06. The deficit is flat in $x$; the excess minus one doubles per octave (0.05, 0.14, 0.29, 0.51, 1.06). Since the generic energy $\sum_h E(h)^2$ scales like $x$ (Poisson-like fluctuation, $e$ constant), an excess that scales like $x^2$ is a deterministic bias of relative order $x^0$ in $E(h)$, not a fluctuation: the all-but-13 pattern in the anchored window has a lag-dependent pair density that the $W$-conditioned main term with the generic tail $S(h)$ does not reproduce, while the random-class sieve and the fully pinned sieve (whose deficit is flat, i.e. of fluctuation type) have none. This changes the reading of 8q: the "excess" is most likely a main-term effect of a pattern that is anchored for all primes but one, and its $p$-dependence (strong for 13, gone by 89) is the size $1/p$ of the missing lattice. What to check first: the mean of $E(h)$ over the classes $c$ of 13, by residue class of $h$ mod 13 and by sign, at two $x$; a bias shows as a mean that scales with $x$, a fluctuation does not. If confirmed, the fully pinned deficit stays the only fluctuation-type effect of the night and the excess becomes a (derivable) correction to the main term for near-symmetric anchors.

That check, run at once (rough36.py: $E/\sqrt{D}$ of all 12 classes $c$ of 13, even lags, $x = 2^{18}$ with $z = 79$ and $x = 2^{20}$ with $z = 128$): the mean over lags of the class-averaged $E/\sqrt{D}$ is +0.002 / −0.004 ($13 \mid h$ / $13 \nmid h$) at $2^{18}$ and +0.008 / −0.003 at $2^{20}$, against an rms of 0.18–0.20: no sign bias by residue class of $h$. The class-averaged $E$ carries 58 % ($2^{18}$) and 49 % ($2^{20}$) of a single realisation's energy, with no growth in $x$; but the class average is nearly the pattern with the 13-lattice removed altogether, so this share is not a bias measurement. The single-realisation rms against random is 1.00 ($2^{18}$) and 1.09 ($2^{20}$) in this per-lag normalisation against 1.05 and 1.29 sum-based (rough35), so part of the excess sits in the lags of large $D(h)$. Conclusion: the $x^2$ scaling of the excess is established, its reading as a main-term bias is neither confirmed nor refuted by the sign test, and the right next test is the scaling of the class-averaged and the class-dependent parts separately over three octaves at fixed $u$.

Done for three octaves (rough36.py at $2^{18}/79$, $2^{20}/128$, $2^{22}/211$; mean squares of $E/\sqrt{D}$ over even lags, in units of the random sieve's): class-averaged part 0.57, 0.58, 0.57; class-dependent part (single realisation minus class average) 0.42, 0.60, 1.23; total 1.00, 1.18, 1.80. The part common to all classes of 13 is constant; the part that depends on the class of 13 grows by a factor 2 per octave from $2^{20}$ on and carries the whole excess. A class-dependent term that grows like $x$ relative to a fluctuation is the signature of a deterministic pair-density term tied to the class $c$ of 13 relative to the anchor; it is this term that a derivation should produce, and it is absent for a random-class sieve (where no other lattice is anchored). Status: computed; the sign test by $h$ mod 13 did not see it because it averages over $c$.

### 8r. The primes against far translates measure the sieve depth, not the deficit (rough32.py)

Primes with $\Lambda$-type weights $\log n$, $W$-conditioned main term with the full tail to $\sqrt{y + x}$, $K = 2$ smooth modes removed, $E(h)$ divided by $\sqrt{D(h)}$ of its own window; the window $[1, 2^{20}]$ against 16 translates in $[2^{28}, 2^{30}]$ and two fresh ones. Even lags, band $x/8 < h \le x/4$: pinned/far 0.437, fresh 1.01, 0.99; whole range 0.441 (fresh 1.00, 0.99); by quartile of $S(h)$: 0.468, 0.465, 0.421, 0.388; $K = 0$ and $K = 4$ identical to three digits. The energies: $e_{\mathrm{pinned}} = 24$ % of $D$, $e_{\mathrm{far}} = 55$ % of $D$. The far value is not the generic level of the origin window's object: the primes at $2^{29}$ are sieved to $2^{15}$ and the primes in $[1, 2^{20}]$ to $2^{10}$, and $e$ grows steeply with the depth of the sieve (section 5: 0.21 → 0.28 between $\theta = 0.5$ and $0.56$ already). So the ratio 0.44 is the depth effect, not the origin deficit, and the $S(h)$ trend across quartiles is uninterpretable for the same reason. The depth-matched comparison for the primes is the $u = 2$ toy (the $z$-rough numbers with $z = \sqrt{x}$ in $[1, x]$ against the same sieve far away, 0.4–0.8 % of $D$ with block weights, 0–1.7 % across normalisations, 8h) or the model-based measurement of blocks 4–7 (1.0–1.4 % of $D$ against the HL prediction); far translates of the primes themselves cannot serve as a reference for the primes near the origin. Recorded so that this control is not tried again.

## 9. Summary of the night of 20 December (sections 8–8o)

1. **A deterministic toy has the origin deficit.** The sieve pinned at class 0 (the $z$-rough numbers) in the window $[1, x]$ has less residual four-point energy than its translates and than random-class sieves of equal density. Established for $2.3 \le u = \ln x/\ln z \le 3.4$ at $x = 2^{18}, 2^{20}, 2^{22}$ by three normalisations (block weights, Buchstab weights, projection of smooth modes), robust in the conditioning modulus $W$ ($2, \dots, 30030$) and in the lag range ($x/2, \dots, x/16$), 7–13 sd1 of a single window. In the primes' unit it is at most 1.4, 1.5, 2.0, 2.0 % of $D$ at $u \approx 2.6$–$2.9$ for $x = 2^{18}, 2^{20}, 2^{22}, 2^{23}$ (about 1.0–1.1 at $2^{16}$–$2^{17}$ with the projection method), which is 20–25 % of the sieve's own energy at every $x$. The shift profile (intact to $y = x/4$, gone by $4x$–$16x$) is block 7's.
2. **Which configurations have it.** Every one- or two-class sieve pattern is mirror-symmetric about one point mod $P$; the deficit is a function of the distance of the window from that point. A two-class sieve with classes $\{a, -a\}$ has it (1.5–2.1 % of $D$), $\{0, a\}$ does not. Removing one prime from the pinned set removes most of it (non-additive); a coset $n \equiv 1 \pmod 4$ keeps a third to a half; the prime 2 is irrelevant.
3. **Mechanism.** Not derived. The pairing of mirrored counts, written down first, predicts 51–56 % and is wrong. The exact expression is the off-diagonal part of a quadratic form in the pair frequencies (8g, 8l); computed on the periodic toy, the deficit has the same spectral spread as the energy (not low-frequency clusters, as 8g guessed). For the mirror pairs (a third to all of the deficit in the toys) the structure is explicit (8o): $\Delta_{\mathrm{mirror}}(c) = 2 \sum_{m>0} R_m \cos(4\pi m c/Q)$ with $R_m \ge 0$, a positive-definite function of the window centre $c$, maximal for the centred window and negative on the ray; the remainder sits in near-anti-diagonal pairs and is open. As a function of the window centre the energy has a peak of height 1.6–2.2 within $X/4$ of the symmetry point (the windows overlapping their mirror image, uniform over lags), and the ray and the windows just beyond it are 20–25 % below the generic level, concentrated in the lags with large $S(h)$, reaching the generic level by $4X$–$16X$ in the big toy (8b); the quantity to derive is this dip and its rise.
4. **The primes' case $u = 2$.** Not settled by this pipeline: the value ranges from 0 to 1.7 % of $D$ with the normalisation (the primes' own count fluctuations enter the weights), and the zone $2.0 < u < 2.3$ that would connect it to the solid regime by continuity has the kink of the density at $z^2$ inside the window, which no normalisation handles at $x \ge 2^{20}$ (at $2^{18}$ the projection method shows the deficit continuing to $u = 2.25$). The claim of 8d–8e that the toy at $u = 2$ reproduces the primes' deficit was a block-weight artefact and is withdrawn; X34's 1.0–1.4 % of $D$ stands as measured there, neither reproduced nor refuted here.
5. **Negative results of the day (sections 1–7).** The raw residual energy cannot see the deficit (resolution 3 % of $D$); count rigidity, nested smoothness and the $p \mid h$ class ratios show no fingerprint beyond density; the blind test at $2^{22}$ failed on its first prediction; no random sieve of finite depth is the HL reference (Mertens' factor); the \"redundant primes above $\sqrt{x}$\" mechanism has the wrong sign.

Added after the summary was written (8p–8r): the deficit grows mildly with the singular series of the lag (17 → 27 % across quartiles of $S(h)$; a first strong reading was a selection artefact and is withdrawn in 8p); pinning all primes but one gives an excess instead, +30 % at $2^{20}$ and +108 % at $2^{22}$, of shorter range than the deficit (8q, confirmed with the projection method; at fixed $u$ the excess minus one doubles per octave while the deficit is flat, and the growth sits entirely in the part that depends on the class of the missing prime: a deterministic pair-density term of the near-symmetric anchor, the next derivation target); the primes against far translates of the primes measure the sieve depth (ratio 0.44), not the deficit (8r).

Mathematics in this file is written in GitHub's LaTeX syntax (`$...$` inline, `$$...$$` displayed); sections 1–8o were converted from Unicode notation on 21 Dec 2026 with the content unchanged.
