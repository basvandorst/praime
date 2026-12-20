# Q4(n) over F2[t]: pair count, DP, exact values, asymptotics

Working directory: `/home/bas/tien-experimenten/ronde4/`, all files prefixed `q4d`.

## 0. Summary of what was found

1. The three nu cases are confirmed from the definition (section 1), and the
   consequences stated in the task (t(t+1) | h and t(t+1) | k, and
   t^2+t+1 dividing at least one of h, k, h+k) are correct.
2. The exact pair count is **not** a function of (deg a, deg b, deg c) alone.
   It is a function of the two successive minima of a rank-2 lattice over
   F2[t]. In one regime those minima are forced by the degrees and the naive
   formula 2^(2(n-2))/(|a||b||c|) is exact; in the complementary regime the
   count depends on the actual polynomials. I prove the regime split, give the
   exact count in both regimes, exhibit explicit triples with equal degrees
   and different counts, and measure how much the degree-only DP is wrong by.
3. Because of (2) the divisor-sum DP over prime degrees cannot be made exact.
   Built and measured, it reproduces Q4(n) only to 4 to 6 significant digits,
   failing the 8-digit gate. The error is not a bug: it is the boundary regime.
4. Q4(n) was therefore computed exactly by a different route of cost
   O(n^2 2^n) instead of O(4^n): an XOR (Walsh) convolution over the additive
   structure h + k + (h+k) = 0, combined with a Dirichlet expansion of the one
   non-separable factor (the gcd factor). This agrees with direct enumeration
   to 1e-16 for every n from 8 to 18, and with a from-the-definition
   enumeration (distinct residues counted mod every prime) for n = 7, 8, 9, 10.
   It gives all of n = 8 .. 27 in 13 s at n = 27.
5. Q4(n) = M * 4^n - 64*C3 * 2^(n-2) * (a*(n-2)^2 + b*(n-2) + c + O(1/n)),
   with M = 4.177118742088905, a = 0.1502476684763372 (closed form, derived),
   b = 2.09102(10), c = 4.9507(10).

## 1. The three nu cases, from the definition

{0, h, k, h+k} is the F2-span of {h, k} as a set. Its reduction mod P is the
span of {h mod P, k mod P}, so nu_P is a power of 2 and equals 2^(dim of that
span):

* dim 0: P | h and P | k, so nu_P = 1.
* dim 1: exactly one of h mod P, k mod P, (h+k) mod P is zero (if h = 0 mod P
  and k /= 0 mod P then h+k = k /= 0 mod P), so nu_P = 2 exactly when P
  divides exactly one of h, k, h+k.
* dim 2: P divides none of them, nu_P = 4.

Also nu_P <= |P|, which is what kills the degree-1 primes.

## 2. Local factors

With q = |P| and f(nu) = (1 - nu/q)/(1 - 1/q)^4:

* deg P = 1 (q = 2): only nu = 1 and nu = 2 are possible. f(2) = 0, f(1) = 8.
  So S4 = 0 unless t | h, t | k, (t+1) | h, (t+1) | k, and then the two
  degree-1 primes contribute the factor 8 * 8 = 64.
* deg P = 2 (q = 4, P2 = t^2+t+1): f(4) = 0, f(2) = 128/81, f(1) = 64/27.
  So S4 = 0 unless P2 divides at least one of h, k, h+k.
* deg P >= 3: f(4) = (q-4) q^3 / (q-1)^4 =: v_d is nonzero. Normalising by it,
  alpha_P = f(2)/f(4) = (q-2)/(q-4) and beta_P = f(1)/f(4) = (q-1)/(q-4).

Only finitely many P divide h, k or h+k, so

    S4(h,k) = 64 * C3 * [degree-2 factor] * prod_{deg P >= 3} (alpha or beta or 1)

with the convergent global constant

    C3 = prod_{d>=3} [ (2^d - 4) 2^(3d) / (2^d - 1)^4 ]^(I(d))
       = 0.6239697490864215735425809756548166...

(log of each factor is -6/q^2 + O(1/q^3), and I(d) ~ 2^d/d, so the d-th term of
log C3 is ~ -6/(d 2^d); summed to d = 330 in 140-digit arithmetic. Note that a
naive `log((q-4)q^3/(q-1)^4)` in long double silently drops every d >= 33 and
then produces garbage from d >= 66, which costs 12 percent in C3. Use
`log1p((-6q^2+4q-1)/(q-1)^4)`.)

Because t(t+1) must divide both h and k, write h = t(t+1)h', k = t(t+1)k',
deg h' < m and deg k' < m with **m = n - 2**. For every prime of degree >= 2,
P | h iff P | h'. Degenerate pairs are h' = 0, k' = 0, h' = k'.

## 3. The configuration expansion

For a prime of degree >= 3, with A = 1_{P|h}, B = 1_{P|k}, C = 1_{P|h+k}
(so A + B + C is 0, 1 or 3):

    local factor / v_d = 1 + s1 (A + B + C) + s2 * 1_{P|h and P|k},
    s1 = alpha - 1 = 2/(q-4),  s2 = beta - 1 - 3(alpha - 1) = -3/(q-4).

The same linear form holds at P2 with "unused" weight 0 instead of 1:

    local factor at P2 = (128/81)(A + B + C) - (192/81) * 1_{P2|h and P2|k}.

Expanding the product over primes gives a sum over **configurations**: each
prime of degree >= 2 is unused (weight 1, or 0 at P2) or takes one of four
roles, h, k, h+k or "both", with weight s1, s1, s1, s2. Writing

* p = product of the h-role primes, r = of the k-role, u = of the (h+k)-role,
  w = of the "both"-role primes,
* a = p w, b = r w, c = u (the task's a, b, c; gcd(a,b) = w, gcd(a,c) = gcd(b,c) = 1),

a configuration imposes a | h', b | k', c | (h' + k').

## 4. The exact pair count, with its regimes

### 4.1 Symmetric reduction

Since w | h' and w | k', put h' = w H, k' = w K, S = H + K, and
**m' = m - deg w**. The conditions become p | H, r | K, u | S with
deg H, deg K, deg S < m'. H + K + S = 0 and any two of them determine the
third, so the count is symmetric under permuting (p, r, u). Write
P = deg p, R = deg r, U = deg u, Sigma = P + R + U, and e1 <= e2 <= e3 for the
sorted (P, R, U).

### 4.2 The count is a lattice count

    M = { (H,K,S) in F2[t]^3 : H + K + S = 0, p|H, r|K, u|S }

is a free F2[t]-module of rank 2. Give it the norm ||(H,K,S)|| = max of the
three degrees. Over F2[t] every lattice has a reduced ("orthogonal") basis
v1, v2 with ||f1 v1 + f2 v2|| = max(deg f1 + d1, deg f2 + d2), d_i = ||v_i||.
Hence, with d1 <= d2 the successive minima,

    N(p,r,u; m') = #{v in M : ||v|| <= m' - 1}
                 = 2^(max(0, m' - d1)) * 2^(max(0, m' - d2)),        (*)

and comparing with the surjective case below, d1 + d2 = Sigma.

Bounds on d1 that follow at once: the three "trivial" vectors (0, ru, ru),
(pu, 0, pu), (pr, pr, 0) are pairwise independent with norms e1+e2 <= e1+e3 <=
e2+e3, so d1 <= e1 + e2 and d2 <= e1 + e3, whence

    e2 <= d1 <= min(e1 + e2, floor(Sigma/2)),   d2 = Sigma - d1.

(*) was checked by brute force on 10810 cases (`q4dncheck.c`): for every
pairwise-coprime triple of products of primes of degree >= 2 with
P + R + U <= 9 and every m' from 1 to 10, the direct count equals (*) with d1
computed as the true minimal norm. Zero mismatches.

### 4.3 Regime 1: the naive formula, and when it holds

If e1 + e2 <= m' (and e3 <= m', which holds automatically whenever the count
of nondegenerate pairs is nonzero), reduce modulo the smallest factor: with
P <= R <= U, N = #{(Y,Z) : deg Y < m'-R, deg Z < m'-U, p | (rY + uZ)}; the map
Y -> rY mod p is onto because m' - R >= P, so

    **N = 2^(2m' - Sigma) = 2^(2(n-2)) / (|a| |b| |c|)**                (R1)

exactly, with no dependence on w. In terms of the task's a, b, c the three
sufficient conditions are, equivalently,

    deg(ac) <= n-2   OR   deg(bc) <= n-2   OR   deg(lcm(a,b)) <= n-2.

So the task's guess was the right pair of conditions but joined by OR, not
AND, and a third condition (on lcm(a,b), i.e. on the two divisors of h and k
against each other) is needed to make the list complete.

### 4.4 Regime 2: all three conditions fail

If e1 + e2 > m' (equivalently all three of deg(ac), deg(bc), deg(lcm(a,b))
exceed n-2) then d2 >= m' and (*) collapses to

    **N = 2^(max(0, m' - d1))**                                        (R2)

with e2 <= d1 <= min(e1 + e2, floor(Sigma/2)). Here d1 is a genuine
Diophantine quantity: it is the first minimum of the continued-fraction
expansion of (p^(-1) r mod u)/u, and it is **not** determined by the degrees.

Explicit counterexamples (`q4dd1b.c`, all p, r, u products of primes of degree
>= 2, pairwise coprime):

| (P,R,U) | Sigma | d1 observed | e2 | e1+e2 | floor(Sigma/2) |
|---|---|---|---|---|---|
| (2,5,5) | 12 | 5 and 6 both occur | 5 | 7 | 6 |
| (3,4,5) | 12 | 5 and 6 both occur | 4 | 7 | 6 |
| (4,4,6) | 14 | 6 and 7 both occur | 4 | 8 | 7 |
| (5,5,5) | 15 | 6 and 7 both occur | 5 | 10 | 7 |

Empirically d1 is min(e1+e2, floor(Sigma/2)) for most triples and one less for
a minority, but no degree-only rule can be right.

### 4.5 Degenerate pairs (exact, and degree-only)

Nondegenerate means H, K, S all nonzero. Inclusion-exclusion over the three
bad events (the pairwise intersections are all {(0,0)}) gives, exactly,

    N* = N - 2^(max(0, m'-R-U)) - 2^(max(0, m'-P-U)) - 2^(max(0, m'-P-R)) + 2
       = N - 2^(max(0, n-2-deg(bc))) - 2^(max(0, n-2-deg(ac)))
           - 2^(max(0, n-2-deg(lcm(a,b)))) + 2.

In regime 2 all three subtracted terms are 1, so there **N* = N - 1**.
N* = 0 unless deg a <= n-3, deg b <= n-3 and deg(c w) <= n-3.

So: the degenerate correction is exactly the "boundary" the task expected, it
is degree-only, and it is the dominant part of the surviving quantity (not a
3 percent effect: at n = 27 it is 87 percent of it, see section 9).

### 4.6 How the pair count was checked

`q4dcfg.py <m>` enumerates every configuration explicitly (all 5 roles for
every prime of degree >= 2, pruned by the degree bound), computes N* by direct
pair enumeration, and compares with the formula above.

* m = 5: 94 configurations, 0 mismatches, config sum 1140.1481481481 equal to
  the direct pair enumeration.
* m = 6: 1086 configurations, config sum 5445.393801965212 equal to the direct
  pair enumeration, and exactly 54 mismatches of the formula, **all** of them
  in regime 2 and all of the shape "formula 0, truth 1" (that is, true d1 one
  below min(e1+e2, floor(Sigma/2))). Example: p = t^2+t+1, r, u the two
  irreducible quintics 47 and 61, w = 1, m' = 6.

## 5. The DP, and why it cannot be exact

`q4dp.c` implements the intended DP. State (deg p, deg r, deg u, deg w), each
0..m-1, pruned to max(deg p, deg r, deg u) + deg w <= m-1 (prefixes of valid
configurations are valid, so pruning is safe). Degrees are processed one at a
time; all I(d) primes of a degree share their weights, so a degree is applied
as one multinomial convolution over (j_p, j_r, j_u, j_w) with
multinomial(I(d); ...) * s1^(j_p+j_r+j_u) * s2^(j_w) and shift
(d j_p, d j_r, d j_u, d j_w); d j <= m-1 keeps the tuple list tiny. The
degree-2 prime is the same step with "unused" weight 0, i.e. it must take a
role. Runtime for all of n = 8..27 is 2.7 s.

The DP is arranged to produce the surviving part directly rather than as a
difference of large numbers:

    T(n) := Q4(n) / (64 C3) = 2^(2m) * Phi + E(n),
    Phi = prod over all P of degree >= 2 of (1 + 3 s1/|P| + s2/|P|^2)
        = 1.6736062718604498109337394862...,
    E(n) = sum over valid states f * (N* - 2^(2m'-Sigma))
           - 2^(2m) (Phi - Phi_valid),

the first sum being the degenerate correction (plus the regime-2 deviation)
and the second the configurations whose divisors do not fit in the box. Both
are O(2^m m^2) while the main term is O(4^m), so there is no cancellation.

Measured against the exact values (section 7), with regime-2 counts set to
their rigorous lower bound:

| n | E(n) exact | E(n) DP | relative error of E |
|---|---|---|---|
| 8  | -1409.69748758 | -1412.21298266 | 1.8e-3 |
| 10 | -7893.11391346 | -7906.71309536 | 1.7e-3 |
| 12 | -41775.2793636 | -41811.9627395 | 8.8e-4 |
| 14 | -211618.649861 | -211727.963527 | 5.2e-4 |
| 16 | -1043823.67487 | -1044117.64442 | 2.8e-4 |
| 20 | -23938304.2214 | -23940352.0304 | 8.6e-5 |
| 24 | -518927775.729 | -518940268.662 | 2.4e-5 |
| 27 | -5072759501.09 | -5072806194.22 | 9.2e-6 |

That is 1e-6 to 2e-9 relative on Q4(n) itself, i.e. 4 to 6 correct significant
digits of Q4 and 3 to 5 of E. It fails the 8-digit gate at every n.

The two exact parts of the DP let the boundary regime be isolated. Writing
E = (degenerate) + (truncated configurations) + (regime 2), the first two are
degree-only and exact, so the third follows from the exact E of section 6:

| n | degenerate | truncated | regime 2, exact | regime 2, DP rule | degen share | regime 2 / E |
|---|---|---|---|---|---|---|
| 8  | -955.412      | -460.370      | +6.085  | +3.570  | 67.8% | 4.3e-3 |
| 12 | -31695.5      | -10136.5      | +56.71  | +20.03  | 75.9% | 1.4e-3 |
| 16 | -842054       | -202009       | +239.4  | -54.60  | 80.7% | 2.3e-4 |
| 20 | -2.00848e7    | -3.85416e6    | +642.7  | -1405.1 | 83.9% | 2.7e-5 |
| 24 | -4.47195e8    | -7.17342e7    | +1359.7 | -11133  | 86.2% | 2.6e-6 |
| 27 | -4.43838e9    | -6.34386e8    | +2155.2 | -44538  | 87.5% | 4.3e-7 |

So the boundary configurations contribute very little in aggregate (4e-7 of E
at n = 27), yet the plausible degree-only rule for them
(d1 = min(e1+e2, floor(Sigma/2))) is off by twenty times their own size and
has the wrong sign from n = 15 on. That is the whole of the DP's error.

Note also that the degenerate pairs are not a 3 percent effect on the
surviving quantity: they are 68 percent of it at n = 8 and 87.5 percent at
n = 27, the rest being the truncated configurations. Excluding them is not
optional at any n. The
rigorous interval for the regime-2 part (d1 anywhere in [e2,
min(e1+e2, floor(Sigma/2))]) is wider still: 0.3 percent of Q4 at n = 8 and
3e-9 at n = 27, but 10 to 40 percent of E at every n. No constant was tuned.
The DP is kept because its decomposition is what gives the asymptotics in
section 9; it is not used for the numbers.

## 6. The exact method used instead

Write g = gcd(h',k') = gcd of all three of H = h', K = k', S = h'+k'. Primes
dividing two of H, K, S divide all three, so with
A3(f) = prod over P | f, deg P >= 3 of alpha_P,

    prod_{deg P >= 3} local = A3(H) A3(K) A3(S) * D3(g),
    D3(g) = prod over P | g, deg P >= 3 of beta_P / alpha_P^3,

(the ratio corrects the primes of g, which A3(H)A3(K)A3(S) counts three times
with alpha instead of once with beta). The degree-2 prime keeps its linear
form, and the triple (H, K, S) is symmetric, so with
T_1 = sum over nondegenerate triples with P2 | H of A3(H)A3(K)A3(S) D3(g) and
T_2 = the same with P2 | H and P2 | K,

    T(n) = (384/81) T_1 - (192/81) T_2.

D3 is multiplicative on radicals, so D3 = 1 * delta with delta supported on
squarefree products of primes of degree >= 3, delta(P) = beta/alpha^3 - 1
(= -3/q + O(1/q^2)). Hence

    T_1 = sum over e of delta(e) * sum over H, K with e|H, e|K and P2|H of A3 A3 A3,

and with H = e x, K = e y, S = e (x XOR y) the inner sum is an XOR convolution
of the single array G_e(x) = A3(e*x), x < 2^(m - deg e):

    Z1(e) = 2^(-M) * sum over frequencies of Fhat * Ghat^2,   M = m - deg e,

computed with two Walsh-Hadamard transforms. Setting A3(0) = 0 removes h' = 0,
k' = 0 and h' = k' automatically (the last because then S = 0). T_2 is the same
with e replaced by e*P2 and the array shortened by two bits.

`q4dfwht.c`. One sieve builds the primes and the table A3 on [0, 2^m); a DFS
over squarefree products of primes of degree >= 3 with deg e <= m-1 (5,965,231
of them at m = 25) does one transform pair per e. Cost
sum over e of O((m - deg e) 2^(m - deg e)) = O(m^2 2^m); 13 s and 530 MB at
n = 27. The e-sum is finite and complete (e | h' and h' /= 0 force
deg e <= m-1), so the method is exact, not truncated.

## 7. Validation

Three fully independent implementations.

* `q4ddef.c`: the definition itself. For each admissible pair it reduces
  0, h, k, h+k modulo every prime of degree <= n-1, counts distinct residues,
  forms prod (1 - nu/|P|)/(1 - 1/|P|)^4 over those primes, and multiplies by
  the tail prod_{d >= n} v_d^(I(d)). Nothing from sections 2 to 4 is used.
* `q4dbrute.c`: the pair enumeration described by the task, over h', k' with
  the gcd decomposition and sieved alpha/beta tables.
* `q4dfwht.c`: the exact method of section 6.

Q4(n) from the definition against the enumeration:

| n | from the definition | from the enumeration |
|---|---|---|
| 7  | 45530.7490509662855 | 45530.7490509662856 |
| 8  | 217456.70427449601  | 217456.704274496007 |
| 9  | 960282.680961476095 | 960282.680961476065 |
| 10 | 4064822.34638666227 | 4064822.34638666206 |

T(n) = Q4(n)/(64 C3) from the enumeration against the exact method:

| n | enumeration | exact method | relative difference |
|---|---|---|---|
| 8  | 5445.3938019652305 | 5445.3938019652314 | 1.6e-16 |
| 9  | 24046.70564877803  | 24046.705648778031 | 3.8e-17 |
| 10 | 101788.34671918508 | 101788.34671918508 | 4.8e-17 |
| 11 | 420422.30838715733 | 420422.30838715721 | 2.9e-16 |
| 12 | 1713128.0907587625 | 1713128.0907587619 | 2.9e-16 |
| 13 | 6925249.0303596019 | 6925249.0303595997 | 3.1e-16 |
| 14 | 27866835.272096518 | 27866835.272096517 | 2.7e-17 |
| 15 | 111842529.35040658 | 111842529.35040658 | 8.2e-17 |
| 16 | 448211439.07645261 | 448211439.07645267 | 1.4e-16 |
| 17 | 1794722116.3023646 | 1794722116.3023653 | 4.1e-16 |
| 18 | 7183043631.2290681 | 7183043631.2290700 | 2.6e-16 |

A fourth, structural check: the main term must be the average of S4 over all
pairs. Averaging the local factor over (h, k) mod P gives
q(q^2-3q+3)/(q-1)^3, and indeed v_d * L_d = q(q^2-3q+3)/(q-1)^3 for every
degree, 2*2 = 4 for the two degree-1 primes and 28/27 for P2, so
prod_P E[local] = 4 C3 Phi = M. The numbers confirm Q4(n)/4^n -> M.

A fifth: a long-double rebuild of the exact method (`q4dfwhtl.c`) reproduces
T(n) to 4e-19 relative at n = 24, 25, 26, so the double-precision transforms
are not the limiting error.

## 8. Q4(n), n = 8 .. 27

M = 4 C3 Phi = 4.177118742088905276, 64 C3 = 39.93406394153098071,
C3 = 0.6239697490864215735, Phi = 1.6736062718604498109.

    Q4(n) = 64 C3 T(n),   T(n) = 2^(2(n-2)) Phi + E(n)

| n | T(n) | Q4(n) | E(n) |
|---|---|---|---|
| 8 | 5445.39380196523140 | 217456.704274496041 | -1409.6974875752 |
| 9 | 24046.7056487780307 | 960282.680961476101 | -3373.6595093836 |
| 10 | 101788.346719185081 | 4064822.34638666225 | -7893.1139134614 |
| 11 | 420422.308387157210 | 16789171.3455787927 | -18303.534143429 |
| 12 | 1713128.09075876195 | 68412166.7163932888 | -41775.279363581 |
| 13 | 6925249.03035959975 | 276553337.589405680 | -94364.450129772 |
| 14 | 27866835.2720965170 | 1112835981.60401319 | -211618.64986097 |
| 15 | 111842529.350406575 | 4466326718.46169160 | -471286.33742338 |
| 16 | 448211439.076452674 | 17898904267.4046787 | -1043823.6748671 |
| 17 | 1794722116.30236534 | 71670547749.6984590 | -2298934.7029139 |
| 18 | 7183043631.22906996 | 286848123664.308562 | -5040572.7920471 |
| 19 | 28741331446.6651252 | 1147758167755.86023 | -11005369.419343 |
| 20 | 114985408960.116442 | 4591834673756.37934 | -23938304.221430 |
| 21 | 459985501526.077260 | 18369090430119.5658 | -51887531.274229 |
| 22 | 1840037443468.34236 | 73480172922275.9810 | -112112761.06360 |
| 23 | 7360356694990.18003 | 293928954890213.491 | -241529927.44380 |
| 24 | 29441873971894.7667 | 1175733677752142.32 | -518927775.72856 |
| 25 | 117768459484539.072 | 4702973191351183.98 | -1112114142.9092 |
| 26 | 471075908612196.105 | 18811975455834244.1 | -2377782531.8196 |
| 27 | 1884308072819410.61 | 75248079065513358.8 | -5072759501.0850 |

Precision claimed, per quantity:

* **T(n): 16 significant digits**, i.e. the digits printed above, with the last
  one uncertain. Justification: three independent algorithms agree to 1e-16 to
  4e-16 for n = 8..18, and the long-double rebuild agrees to 4e-19 at n = 24
  to 26. The transforms are done in double, accumulated in long double.
* **Q4(n) = 64 C3 T(n): 16 significant digits**, same as T; C3 itself is known
  to more than 30 digits (section 2), so it does not limit anything.
* **E(n): 10 significant digits.** E is formed as T - 2^(2(n-2)) Phi, a
  cancellation of 5.4 digits at n = 27 (E/T = 2.7e-6), so 16 digits of T leave
  about 10 of E. The long-double rebuild confirms this: E(24) agrees to 2e-11
  relative between the two builds.
* No digit above comes from the DP.

## 9. Asymptotics

    Q4(n) = M 4^n + 64 C3 E(n),    M = 4 C3 Phi = 4.177118742088905,
    E(n) = -2^(n-2) * ( a (n-2)^2 + b (n-2) + c + e/(n-2) + ... ).

**The leading coefficient is exact.** Of the two pieces of E, the degenerate
correction of section 4.5 is the one that grows like m^2 2^m. Its dominant
family is the term 2^(max(0, m'-R-U)) with r, u, w small and p free: that term
is 2^m times a sum over configurations whose generating function in the
h-role degree is

    Ghat(x) = ((128 x^2 + 16)/81) *
              prod_{d>=3} ( 1 + 2^(-d)/(2^d - 4) + (2/(2^d - 4)) x^d )^(I(d)).

Since I(d) * 2/(2^d-4) = 2/d + O(2^(-d/2)/d), log Ghat(x) = -2 log(1-x) +
(analytic at 1), so Ghat has a double pole at x = 1 and the partial sums of its
coefficients up to degree D grow like Chat D^2 / 2 with

    Chat = lim (1-x)^2 Ghat(x)
         = exp( log(144/81) - 3 + sum_{d>=3} [ I(d) log(1 + 2^(-d)/(2^d-4)
                                               + 2/(2^d-4)) - 2/d ] )
         = 0.1001651123175582.

The three degenerate families are related by the symmetry of (p, r, u), so

    **a = (3/2) Chat = 0.1502476684763372.**

This is confirmed by the data without being fitted to it: the second difference
of -E(n)/2^(n-2) in n settles on 0.297150, 0.301221, 0.299935, 0.300195,
0.300735, 0.300232, 0.300585 for n = 21..27, against 2a = 0.3004953.

**The lower coefficients are numerical.** With a fixed at its closed form,
r(m) = -E/2^m - a m^2 is linear to 1e-4 over m = 19..25 and a three-term fit
(m = 23, 24, 25) gives

    b = 2.09102 +/- 0.00010,  c = 4.9507 +/- 0.0010,  e = 0.61 +/- 0.05.

Of b, about 0.60 comes from the truncated-configuration term
-2^(2m)(Phi - Phi_valid) (configurations whose divisors no longer fit the box;
that term is asymptotically linear in m with no m^2 part, measured
-18.90 * 2^m at n = 27 against the degenerate -132.3 * 2^m) and about 1.49 from
the subleading part of the degenerate families, including the shift
deg p <= m - 1 - deg w. I did not push either to a closed form.

Relative form, which is what cancels against the companion quantity. With
m = n - 2:

    Q4(n) = M 4^n * [ 1 - ( 0.0897748 m^2 + 1.250008 m + 2.9581 + O(1/m) ) / 2^m ]

(the bracketed coefficients are a/Phi, b/Phi, c/Phi). The m-coefficient
1.250008 +/- 0.00006 sits on 5/4 to within the fit error, which may or may not
be exact; I have not derived it. The surviving part is therefore
-M 4^n (a/Phi) m^2 / 2^m at leading order, of relative size
0.0897748 (n-2)^2 / 2^(n-2) = 0.359 n^2 / 2^n (1 + O(1/n)), matching the
n^2 / 2^n the task predicted.

Sanity in absolute terms: at n = 24 the main term is M * 4^24 =
1.1757544e15, the surviving part is 64 C3 E(24) = -2.072289e10, ratio
-1.7625e-5; at n = 27, 7.5248282e16 and -2.025759e11, ratio -2.6921e-6. In
both cases main + surviving reproduces the Q4(n) of section 8 to all printed
digits.

## 10. What is missing

* **b and c are not in closed form.** a is. Getting b would need the
  subleading term of the coefficient partial sums of Ghat, the deg w shift, and
  the closed form of the truncated-configuration term; all three are
  mechanical but none is done here.
* **The DP is not exact and cannot be made exact** with state
  (deg a, deg b, deg c). This is a theorem, not a gap: section 4.4 exhibits
  equal-degree triples with different pair counts. A DP that also tracked the
  first lattice minimum would be exact, but the minimum is not built up
  prime by prime.
* The regime-2 contribution was not computed exactly by any divisor-side
  method. It is computed exactly by the method of section 6 only because that
  method never splits by divisor degree.
* The exact method needs 2^m doubles of table plus 2^m of workspace; n = 28
  would need about 1.1 GB and n = 30 about 4.3 GB, so this machine stops at
  about n = 28 without blocking the transform.

## Files

| file | what it is |
|---|---|
| `q4dpoly.h` | carry-less polynomial arithmetic, irreducibility, I(d) |
| `q4ddef.c` | Q4(n) straight from the definition (n <= 10) |
| `q4dbrute.c` | pair enumeration with sieved alpha/beta/D3 tables (n <= 18) |
| `q4dfwht.c` | the exact method, n = 8..27 |
| `q4dfwhtl.c` | long-double rebuild of the same, precision check |
| `q4dp.c` | the divisor-degree DP, with its regime-2 error band |
| `q4dncheck.c` | brute-force check of the lattice pair-count formula (*) |
| `q4dd1b.c` | scan of the first lattice minimum by degree triple |
| `q4dcfg.py` | explicit configuration enumeration vs the N* formula |
| `q4dc3.c` | the C3 precision diagnostic |
| `q4d_final_table.txt`, `q4dfwht_table.txt`, `q4dp_table.txt`, `q4dbrute_table.txt` | outputs |
