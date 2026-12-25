# gapH31: indirect curved encodings, and what rung E can mean (loops 359–362)

Context: GAP_25DEC.md sections 38, 41, 47, 50. Section 50 left one gap in the lattice-count model: an *indirect* curved encoding, a region $R$ in a lattice $\Lambda_p$ of area $\ll p$ whose count determines the window's prime-count parity without its points being the divisor pairs. Tests: `tests.py`, output `tests_output.txt`.

## A. What rung E can mean (clarification, derived)

The plan's rung E: "cost polylog in $p$, candidate-free". Two readings.

**Cost reading.** Per-candidate deterministic primality testing already gives polylog per gap. With the wheel of section 46 the gap $g \approx \ln x$ holds $g\,s_z \approx u\,\omega(u)$ rough candidates (about $2.3$ at $z = 1000$, $x = 10^{12}$; asymptotically $e^{-\gamma}\ln x/\ln z$). AKS in the Lenstra–Pomerance form costs $(\log n)^{6 + o(1)}$ bit operations per candidate, so the per-gap cost is

$$(\ln x)^{7 + o(1)} \text{ unconditionally (AKS on every rough candidate), } (\ln x)^{5 + o(1)} \text{ under ERH (Miller).}$$

(With the mean gap $\ln x$ and no wheel: the same exponents; the wheel saves the constant $e^{-\gamma}/\ln z$.) The cost target of rung E is therefore **met already**, by the classical route the plan excluded. No lattice encoding can do better than $h\,\mathrm{polylog}$ for the next gap in a way that changes the exponent of $\ln x$ by more than a constant, since $h \sim \ln x$ is itself a polylog factor.

**Structure reading.** The plan's words "from an analytic quantity, without testing any candidate" ask for a *global* encoding: one quantity attached to $p$ (or to the two endpoints $p$ and $p + h$) whose evaluation yields the window parity. The known global quantities all cost a power of $p$: hull counts $x^{1/3}$ (sections 32, 36), the full parity $x^{5/12}$, characters $x^{1/2}$, zeros $x$. Section 50 showed that inside the lattice-count model a global encoding must be curved and indirect to go below $p^{1/3}$. So:

> **Rung E, sharp form.** The cost barrier for the next gap is polylog by per-candidate methods. What remains is structural: a global (endpoint) encoding of the window parity by a lattice count of small affine perimeter. No lower bound forbids it (section 41) and no construction is known (this note). The lattice route's real theorem is the long-interval one (section 44).

## B. Constructive attempts

### B1. Lattices depending on $p$ (refuted as a family, proved + computed)

$\Lambda_{p, q} = \{(u, v) : u \equiv pv \pmod q\}$, index $q$; region a box of side $B$. *(Proved)* the count depends on $p$ only through $p \bmod q$ (the lattice does). *(Computed, T1)* $q = 997$, $B = 60$, 4000 consecutive $p$ near $10^5$: the count is invariant under $p \to p + q$ (200 shifts checked), and as a primality score it has AUC $0.496$; 314 of the 997 residue classes contain both primes and composites in the sample. By Dirichlet every class coprime to $q$ contains infinitely many primes and composites, so no function of $p \bmod q$ decides primality: *(proved)* any encoding whose lattice and region depend on $p$ through $p \bmod q$ alone is impossible. With several moduli $q_1, \dots, q_k$, $\prod q_i > p$, the data determine $p$ (CRT), and the encoding is a straight-line program in disguise (section 41): no obstruction and no construction.

Fractional-part sums $\sum_{v \le V}\{pv/q\}$ over such lattices are Dedekind-type sums $s(p, q)$, computable in polylog by reciprocity (classical). *(Computed, T2)* for three moduli $101, 103, 107$ (product $> p$) and 3000 consecutive $p$ near $5\cdot10^5$, the quantised triple $(s(p, 101), s(p, 103), s(p, 107))$ carries mutual information $0.018$ bits with primality against a shuffled null of $0.017 \pm 0.003$ bits (entropy of primality $0.38$ bits): nothing beyond the null. The continued fractions of $p/q_i$ know $p$ but not, in any visible way, its primality; a polylog primality test built from polylog many Dedekind sums would be a new kind of test. Status: no construction, no obstruction.

### B2. Representation numbers in dimension $d \ge 3$ (refuted on cost, derived + computed)

$\sum_{n \in W} r_Q(n)$ is the lattice count of a thin shell $\{Q \in W\}$ in $\mathbb R^d$; its boundary is a convex surface of volume scale $V \sim p^{d/2}$. Bárány–Larman: the lattice hull of a convex body of volume $V$ in $\mathbb R^d$ has $\Theta(V^{(d - 1)/(d + 1)})$ vertices, so counting by hull costs at least

$$p^{\frac{d(d - 1)}{2(d + 1)}}: \quad d = 2: p^{1/3};\ d = 3: p^{3/4};\ d = 4: p^{6/5};\ d \to \infty: p^{d/2}.$$

*(Computed, T3)* lattice points in a 3-ball of radius $R$: hull vertices $150, 222, 342, 606, 1158$ at $R = 8, 12, 16, 24, 32$, ratio to $R^{3/2}$ between $5.2$ and $6.6$ while the ratio to $R^2$ falls from $2.3$ to $1.1$: consistent with the exponent $3/2$ (that is $p^{3/4}$ with $R = \sqrt p$). Plane: $68, 204, 468$ at $R = 100, 400, 1600$, ratio to $R^{2/3}$ $3.2$–$3.8$. **The plane is the best dimension for direct convex encodings**; this also explains section 42 (three linear coordinates: the three-dimensional count is worse unless a window pins one of them).

### B3. Everything through Dirichlet convolution is direct (proved)

*(Proved, T4 checks one case)* For arithmetic $f, g$: $\sum_{n \in W}(f \ast g)(n) = \sum_{(d, e) : de \in W} f(d)g(e)$, a weighted count of the divisor-pair shell. The identities $2^{\omega} = \mu \ast_{\square} \tau$ (section 32), $\Lambda = \mu \ast \log$, $1_{\rm prime} = $ (any convolution expression) all land on the shell, whose hull has $\Theta(p^{1/3})$ vertices (section 50, direct-curved theorem). So an indirect encoding must avoid Dirichlet convolutions.

Other characterisations of primality and why each fails as a small-area count: Wilson $(n - 1)! \equiv -1$: a product, not a count. Fermat, AKS, Lucas: polynomial congruences, per-candidate straight-line programs; as lattice counts they have no natural small-area form. Class numbers $h(-4n)$ (Kronecker–Hurwitz): refuted on cost in section 47. Roots of $x^2 \equiv 1 \pmod n$: $2^{\omega(n)}$ on a parabola, affine perimeter $p^{2/3}$ (section 47). Kloosterman-type counts $\#\{xy \equiv 1 \pmod n,\ x, y \le X\}$: divisor pairs of $1 + kn$, direct in disguise. Degenerate-lattice statistics $\{x \equiv ay \pmod n\}$ over $a$: the degenerate proportion is $1 - \varphi(n)/n \approx 2/\sqrt n$ for a balanced semiprime, needing $\sqrt n$ samples.

## C. An invariant definition of "global"

Say an encoding of the window $(p, p + h]$ is an **endpoint encoding** if it is $G(p + h) - G(p)$ for one function $G(y)$ given by lattice counts of regions $R_y$ depending on the single integer $y$. The tower of section 32 is one ($G = $ the summatory tower at $y$); per-candidate tests are not (they depend on each $p + t$ separately and their cost is $\sum_t$). This is invariant under re-parametrisation of the lattice, unlike "the points are not indexed by $t$" (every shell point $s^2ab \in W$ has its own $t = s^2ab - p$, yet the count is global).

Consequences *(derived)*:

1. For an endpoint encoding the difference count is the count in $R_{p + h} \triangle R_p$. Its cost is small only if the regions differ in a small area **and** the boundary where they differ has small affine perimeter. Section 45 proved for the hyperbola that hull$(p + h)$ and hull$(p)$ differ only at the shell rows (about 4 edges each), but the *walk* that finds where they differ is the full $p^{1/3}$: locality of the change is not locality of the search.
2. The requirement that pulls the other way: $G(p + h) - G(p)$ must detect a divisor of $p + t$ near $\sqrt{p + t}$ for every $t$, so the region's dependence on $y$ must be felt along the whole balanced range. For direct encodings this forces the full arc (section 50). For an indirect one, nothing proved forces it; this is the exact gap.
3. Can an endpoint encoding beat $h\,\mathrm{polylog}$? Only if its cost is $o(h)$ in the window length, which for the next gap ($h \sim \ln x$) is a change of constant inside the polylog, not of exponent. Where endpoint encodings matter is long intervals: at $h = x^\theta$ the tower's $x^{1/3 + \theta/6}$ beats $h\,\mathrm{polylog}$ for $\theta > 1/3 + \theta/6$, i.e. $\theta > 2/5$, and beats per-number factoring for $\theta > 4/25$ (section 41).

## D. Clarified statement of rung E for the plan

> Rung E (structural form). An endpoint encoding $G$ of the window parity, $G$ a lattice count of regions with polylog description or small affine perimeter, with $G(p + h) - G(p)$ computable in $p^{o(1)}$. Known: direct (divisor-pair) encodings cost $\Theta(p^{1/3})$ (section 50); periodic flat encodings are impossible (section 50); higher dimensions are worse (B2); lattices depending on $p$ through one modulus are impossible (B1); no lower bound exists for indirect encodings (section 41) and none is known (this note). The cost target of rung E is met by per-candidate AKS at $(\ln x)^{7 + o(1)}$ per gap; the structural target is open.

## Classical vs ours

Classical: Dirichlet's theorem, Dedekind reciprocity, Bárány–Larman, Blaschke, AKS and Lenstra–Pomerance, Miller under ERH, the convolution identity. Ours: the two-reading clarification of rung E with the per-gap cost, the endpoint-encoding definition and its consequences, the dimension table with the 3-ball check, the B1 tests (AUC $0.496$, MI at null), the statement of the gap.
