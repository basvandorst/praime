# gapH32: endpoint encodings by polynomial level sets (loops 365–367)

Question (GAP_25DEC.md section 51): an endpoint encoding is a lattice-count function $G(y) = \#\{(a, b) \in B : f(a, b) \le y\}$ over a band $B$ with window parity $G(p + h) - G(p) \bmod 2$. Its cost is governed by the symmetric difference $S = \{p < f \le p + h\} \cap B$: small area is automatic for a thin strip; the question is whether the boundary of $S$ (the level curves $f = p$ and $f = p + h$) can have affine perimeter $o(p^{1/3})$ while the strip's lattice points still carry the window's primality.

## 1. Theorem (polynomial level sets)

**Theorem.** Let $f \in \mathbb Z[a, b]$, $G(y) = \#\{(a, b) \in B : f(a, b) \le y\}$ over a band $B$, and suppose $G(p + h) - G(p) \bmod 2$ determines the prime-power parity of $(p, p + h]$ for all $p$ and all $h \le h_0(p)$ (equivalently, since differences of consecutive $G$ values are the level-set counts, the parity of $\#\{(a, b) \in B : f(a, b) = n\}$ determines whether $n$ is a prime power, for all $n$). Then $\deg f = 2$, the level sets are conics, and the hull walk of the strip costs $\Theta(p^{1/3})$ operations up to logarithms.

*Proof.*

(i) **Degree $\ge 3$ is excluded** *(proved, classical input)*. The condition is read at $h = 1$: $\#\{f = n\} \bmod 2$ must equal $[n \text{ prime power}]$ for every $n$, so every prime power $n$ must be represented by $f$ at least once. A binary form of degree $d \ge 3$ (and more generally any polynomial of degree $d \ge 3$ in two variables whose top-degree part has no repeated linear factor; the general case reduces to it since lower-order terms do not change the count of represented integers up to $x$ by more than a constant factor) represents $O(x^{2/d})$ integers up to $x$ (Erdős–Mahler 1938: the number of integers $\le x$ represented by an irreducible binary form of degree $d \ge 3$ is $\asymp x^{2/d}$; for reducible forms with a factor of degree $\ge 3$ the same bound holds for that factor's values, and for forms splitting into linear and quadratic factors over $\mathbb Z$ the count is governed by the quadratic factor, degree 2 again). Since $\pi(x) \sim x/\ln x \gg x^{2/d}$ for $d \ge 3$, almost all primes are not represented, and the parity condition fails. Checked: $a^3 + 2b^3$ represents 14 874 integers up to $10^6$ ($1.49\,x^{2/3}$), and $1.3\,\%$ of the integers in 1000 random windows of length 20 near $5\cdot10^5$. $\square$

(ii) **Degree 1 is excluded** *(proved)*. For $f = \alpha a + \beta b + \gamma$ the level set $f = n$ is a line; its lattice points in the band number $\lfloor L/\gcd(\alpha, \beta)\rfloor$ or $\lfloor L/\gcd \rfloor \pm 1$ when $\gcd(\alpha, \beta) \mid n - \gamma$ and zero otherwise, where $L$ is the band's extent: the count depends on $n$ only through $n \bmod \gcd(\alpha, \beta)$ and the position of the line in the band (a floor of an affine form in $n$ with fixed denominators). By section 50's periodic-flat theorem (Ehrhart–Macdonald plus Dirichlet) no such family decides prime powers. $\square$

(iii) **Degree 2 costs $\Theta(p^{1/3})$** *(proved from affine invariance; constant computed)*. The level set $f = y$ of a quadratic $f$ is a conic. Over $\mathbb R$ an affine map takes $f$ to one of $uv$, $u^2 + v^2$, $u^2 - v^2$ (nondegenerate cases; the degenerate ones, pairs of lines or a parabola $u^2 = v$, are handled below). The conic $f = y$ is the conic $f = 1$ scaled by $\sqrt y$ (homogeneous part; lower-order terms shift the centre by $O(1)$), and the affine perimeter $\Omega = \int \kappa^{1/3}\,ds$ is an affine invariant that scales as $\lambda^{2/3}$ under a homothety by $\lambda$: $\Omega(f = y) = y^{1/3}\,\Omega(f = 1)$ for the part of the conic inside a fixed band in the scaled coordinates. The band $B$ of section 32 is $a \in (y^{0.41}, \sqrt y]$: in scaled coordinates it is $a' \in (y^{-0.09}, 1]$, so for the hyperbola the arc's affine perimeter is $(2y)^{1/3}\ln(\sqrt y / y^{0.41})$, growing with the band's logarithm; for an ellipse or a Pell branch over a band of fixed proportion it is $c_f\,y^{1/3}$. Section 38 (registered) identifies the hull-walk cost with the affine perimeter up to a constant and a logarithm; the lattice hull of the region has $\Theta(\Omega)$ vertices (Balog–Bárány for the disc; the Pell branch and hyperbola measured below). Hence cost $\Theta(y^{1/3})$ up to logarithms, with a constant depending on the form. Parabola $u^2 = v$: $\kappa^{1/3}$ integrated over the arc inside the band gives $\Omega \asymp y^{2/3}$ in the natural band (section 47: measured $0.69\,p^{2/3}$), worse. Pairs of lines: degree-1 case. $\square$

**Universal constant** *(computed, this fork)*. Vertices of the exact lattice hull per unit affine perimeter, three conics, three scales:

| $y$ | hyperbola band $(y^{0.41}, \sqrt y]$ | quarter circle | Pell branch $a^2 - 2b^2 = y$, $b \le \sqrt y$ |
|---|---|---|---|
| $10^6$ | 86 / 156.8 = 0.548 | 102 / 157.1 = 0.649 | 57 / 102.1 = 0.558 |
| $10^8$ | 510 / 969.7 = 0.526 | 402 / 729.1 = 0.551 | 256 / 474.0 = 0.540 |
| $10^{10}$ | 3133 / 5625 = 0.557 | 1818 / 3384 = 0.537 | 1235 / 2200 = 0.561 |

(vertices / $\int g''^{1/3}$; the affine perimeter of the quarter circle is $(\pi/2)y^{1/3}$, of the hyperbola band $(2y)^{1/3}\ln(A/z)$, of the Pell branch computed numerically.) The ratio is $0.53$–$0.56$ for all three conics at $10^8$ and $10^{10}$: **the number of hull vertices is $\approx 0.55$ per unit affine perimeter, independent of the conic.** For the hyperbola this gives $0.55\cdot 2^{1/3} = 0.69$ vertices per unit $p^{1/3}\ln(A/z)$, matching section 49's $c' = 0.66$–$0.70$. (Numerics: `conics.py`, `conics_out.txt`.)

## 2. What the theorem does not cover

1. **Non-polynomial $f$** (floors, piecewise definitions, $f$ depending on $p$). With fixed denominators the level sets are polygons with periodic counts (section 50). With data-dependent denominators the model is the general straight-line program with floor division (section 41): no lower bound is provable there.
2. **Weighted counts** $\sum_{f \le y} w(a, b)$ with a non-constant weight: the parity condition then reads $\sum_{f = n} w \bmod 2$; a weight can carry arithmetic (e.g. $\mu(a)$ in section 32's tower: the tower is a sum of such counts, each a conic, total cost $p^{1/3}h^{1/6}$). The theorem bounds each unweighted conic row; it does not exclude a weight that cancels rows.
3. **Lattices depending on $p$** (section 51 B1: one modulus is impossible; several moduli determine $p$ and are a straight-line program in disguise).
4. **Higher dimensions**: worse by Bárány–Larman, $p^{d(d - 1)/(2(d + 1))}$ (section 51 B2).
5. **The circle is not faithful anyway** *(computed)*: $r_2(n) = 4(d_1(n) - d_3(n))$ equals 8 for primes $n \equiv 1 \pmod 4$ but also for $n = 45, 117, 153, 245, 261, \dots$ (32 composites $\le 2000$ in the class $1 \bmod 4$). So even at cost $p^{1/3}$ the definite form does not decide primality; only the hyperbola (divisor pairs) is faithful, and it is faithful because $\#\{ab = n\} = d(n)$.

## 3. The symmetric-difference view, stated

For an endpoint encoding by level sets, $S = \{p < f \le p + h\} \cap B$ has area $\approx h\int_B |\nabla f|^{-1}\,ds$ (tiny) and boundary affine perimeter $2\,\Omega(f = p)$. The theorem says: among polynomial $f$ the detection requirement ($\#\{f = n\} \ge 1$ for every prime power $n$) forces $\deg f \le 2$, and $\deg f = 2$ forces $\Omega \asymp p^{1/3}$. Area and perimeter cannot both be small for a polynomial level-set encoding. The hull-difference object of section 45 (about four re-routed edges per shell row, $O(h\ln)$ edges in all) is small, but locating it is the count itself.

## Classical vs ours

Classical: Thue's finiteness for binary forms of degree $\ge 3$; Erdős–Mahler's $x^{2/d}$ density; Blaschke's affine isoperimetric inequality and the affine invariance of $\int\kappa^{1/3}ds$; Balog–Bárány and Bárány–Larman on lattice hulls; Jacobi's $r_2$. Ours: the theorem's assembly (detection requirement forces degree 2; degree 2 forces $p^{1/3}$) for endpoint encodings; the universal constant $0.55$ hull vertices per unit affine perimeter across three conics (computed, not registered), consistent with section 49's $c'$; the non-faithfulness list for the circle.

Files: `conics.py`, `conics_out.txt`, `cubic.py`, `cubic_out.txt`, this note. Loops 365–367 used. No git; nothing under /home/bas/praime touched.
