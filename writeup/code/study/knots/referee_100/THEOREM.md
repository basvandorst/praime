# Draft: the whole as one proposition (referee_100, 25 Dec 2026)

Written from the headings of 10a–10l and the Rule paragraph of 10m only, plus the
measurement of this referee on the untouched cell [2.4e6, 2.6e6). Error sizes are
empirical (this cell and the 10m cell); nothing below is proved beyond what is
labelled.

## Setting

Cell: $W = [x_1, x_2)$ with $x_c = (x_1+x_2)/2$ and width $x_2 - x_1 = h$ (here
$h = 0.08\,x_c$). Primes $\mathcal P = \{p \in W : p \equiv 1 \pmod 4\}$, $P = |\mathcal P|$.
Reference: $\mathcal R_z = \{n \in W : n \equiv 1 \pmod 4,\ \mathrm{spf}(n) > z,\ n \ne \square\}$,
$J = |\mathcal R_z|$, $\delta = P/J$. Moduli: odd squarefree $k$ with $r = k/x_c$,
class $c = k \bmod 4 \in \{1, 3\}$. Column sums $S_{\mathcal A}(k) = \sum_{n \in \mathcal A} (n/k)$
(Jacobi). Profiles
$$V_{\mathcal P}(r, c) = \mathbb E_{k}\Big[\frac{S_{\mathcal P}(k)^2 - P}{P}\Big],\qquad
V^{(z)}_{\rm ref}(r, c) = \mathbb E_{k}\Big[\frac{S_{\mathcal R_z}(k)^2 - J}{J}\Big],$$
the mean over odd squarefree $k \equiv c \pmod 4$ in a $1/6$-octave bin of $r$.

## Proposition (thinning law, level 31)

For $r \in [0.25, 9]$, both classes, and cells with $x_c$ between $3.5 \cdot 10^5$ and
$2.5 \cdot 10^6$,
$$V_{\mathcal P}(r, c) = \delta\, V^{(31)}_{\rm ref}(r, c) + E(r, c),$$
with $|E(r, c)| \le 0.025 + 0.10\,|V_{\mathcal P}|$ in every bin (registered error),
and in fact $|E| \le \varepsilon_{\rm stat} + \varepsilon_{\rm sys}$, where
$\varepsilon_{\rm stat}$ is the prime-bootstrap s.e. of the measurement (here
$0.01$–$0.03$) and $\varepsilon_{\rm sys}$ the residual of the rule, empirically
$\le 0.01$ at the peak (10l: the class-1 offset is about $+1\,\%$ of $V$) and not
resolved from zero elsewhere. Measured on the untouched cell $[2.4\cdot10^6, 2.6\cdot10^6)$ (this referee, own code, $\le 2500$ moduli per bin and class): mean $|E| = 0.022$ (class 1) and $0.025$ (class 3), max $|E| = 0.060$ and $0.065$; jackknife s.e. of the measurement $0.016$–$0.051$ per bin (median $0.038$); $\chi^2/\mathrm{dof} = 0.58$ and $0.89$; mean residual over the 31 bins $-0.0015 \pm 0.0070$ and $+0.0012 \pm 0.0066$. So at this cell $E$ is not resolved from zero: $|E_{\rm sys}| \lesssim 0.01$ on average, $\lesssim 0.04$ in any one bin at the $1/6$-octave resolution.

## What each ingredient is

1. **Proved (identities).** $S_k$ as the Gauss expansion in the dual variable (functional
   equation of the Jacobi character, exact for squarefree $k$); the dual-square formula
   $\mathbb E_n[\chi_k(n)] = \rho(n)\,\mathbf 1[n = \square]$ over squarefree $k$; the shift
   identity $(p/k) = ((p-k)/k)$; the class split $k \bmod 4$ as the $\chi_4$ twist; the
   class-$8$ split as the covariance of columns $k$ and $2k$ (9vv, 9ww, 10d).
2. **Theorems from the literature.** The prime number theorem in arithmetic progressions
   (Siegel–Walfisz for the moduli $v$ of the Farey arcs, 10h/10j); Gauss sums and
   quadratic reciprocity; the sieve-ladder density of $\mathcal R_z$ (Mertens, exact
   count by inclusion–exclusion); Parseval for the complement limit $-G$ (loop 173).
3. **Conjectural inputs.** The Hardy–Littlewood prime-pair conjecture, used for (a) the
   square-shift count $\#\{p : p - k = \pm m^2\}$ (10a), (b) the folded Goldbach count
   $\#\{p + p' = 2k\}$ (10d, class-3 peak), (c) the cross terms between squarefree cores
   (10c), (d) the ladder constant $F_{\rm sm}$ as a pair sum over the smooth families
   (10l). Each has been checked at the $1$–$3\,\%$ level on fresh cells, none proved.
4. **Empirical.** The sieve level $z = 31$ (chosen as the level at which the ladder
   has converged, 10l; the rule with $z = 7$ fails the wide windows by $-0.14$, loop
   z_zero); the thinning being *symbol-blind* (a statement about the primes, equivalent
   in content to a Hardy–Littlewood-type independence of $(n/k)$ and primality within
   $\mathcal R_z$; checked, not derived); the size of $E$ (this referee and 10m).

## Honest status

The proposition is a *registered empirical law with every constant derived*: the
prediction side is deterministic and data-free except $P$. It is not a theorem: the
thinning step is exactly the content of the Hardy–Littlewood conjecture restricted to
the cell, and $z = 31$ is a convergence level, not a derived constant. A proof would
need (i) Hardy–Littlewood in the form "primes are equidistributed among the $31$-sieved
integers with respect to every Jacobi character of conductor $\le 9 x_c$ up to an
error $o(\sqrt P)$ per column", which is beyond current technology (it is a
large-sieve statement with the sign of the error controlled), or (ii) a statement under
GRH plus a pair-correlation hypothesis for the columns.
