# Parity of prime counts in residue classes by class-restricted lattice counts (fork gapH12, loops 273-275)

Setting: k >= 2, a coprime to k, pi(x; k, a) = #{p <= x : p = a mod k}.

## 1. The twist by a real character is the wrong object (derived)

g(n) = 2^omega(n) chi(n), chi real mod k: g(p^e) = 2 chi(p)^e in {2, -2} = 2 mod 4 for p not dividing k.
So sum_{n<=x} g(n) = sum_{n<=x, (n,k)=1} 2^omega(n) (mod 4): the twist is invisible mod 4 and the
identity "sum of g = 2 sum_{p^e} chi(p^e) mod 4" only returns S_chi = pi(chi=1) - pi(chi=-1) = pi_coprime
(mod 2), which is trivial. Mod 8 one gets 2 S_chi + 4 #{omega = 2, coprime} (mod 8), and #{omega = 2}
mod 2 is the x^(1/2) object of the repo (2^omega mod 8). S_chi mod 4 is therefore NOT obtained below x^(1/2)
by this route. The right object is the restriction to a class, not the twist (a character is a linear
combination of class indicators; the class indicator is what Theorem A can carry).

## 2. The chain (each step labelled)

(a) [proved] For n > 1, 2^(omega(n)-1) = #{u < v coprime : uv = n}. Hence
    V_a(x) := #{u < v coprime : uv <= x, uv = a mod k} = sum_{1<n<=x, n=a} 2^(omega(n)-1)
            = PP(x; k, a) (mod 2),   PP = #{p^e <= x : p^e = a mod k}.
(b) [proved, exact] V_a(x) = sum_{g >= 1, (g,k)=1} mu(g) D_half(x/g^2 ; a g^(-2) mod k),
    D_half(Y; c) = #{u < v : uv <= Y, uv = c mod k}. (Pairs with gcd g: u = g u', v = g v'; g must be coprime
    to k since a is.)
(c) [proved] mod 2, mu(g) = |mu(g)| = sum_{d^2 | g} mu(d); iterating as in the repo's Identity 2 (all
    integers restricted to those coprime to k, which is closed under the substitutions):
    V_a(x) = sum over tuples (t2, t3, ...) coprime to k of G(x/(t2^4 t3^8 ...); a (t2^4 t3^8 ...)^(-1))  (mod 2),
    G(Z; c) = #{(u, v, m) : u < v, u v m^2 <= Z, u v m^2 = c mod k} = sum_{(m,k)=1} D_half(Z/m^2; c m^(-2)).
(d) [proved] D_half(Y; c) = (D(Y; c) - Sq(Y; c))/2 with D the ordered pairs and Sq = #{u : u^2 <= Y, u^2 = c}.
    D(Y; c) = 2 sum_{u <= sqrt Y, (u,k)=1} #{v <= Y/u : v = c u^(-1)} - sum_{u <= sqrt Y} #{v <= sqrt Y : v = c u^(-1)},
    and #{v <= M : v = s mod k} = floor((M + k - s)/k) (1 <= s <= k), so with u = k t + r the first sum is
    sum_t floor((Y + (k - s) u)/(k u)), the floor of a convex decreasing function of t: one hull walk per
    residue r (k walks, each about Y^(1/3) operations).
(e) [proved] pi(x; k, a) = PP(x; k, a) - sum_{e >= 2} #{p <= x^(1/e) : p^e = a mod k}; the e >= 2 terms are
    read from a sieve up to sqrt x (the repo's leaf convention).

## 3. Cost

Implemented: G by the plain sum over m (classlib.py): sum_m (Z/m^2)^(1/3) ~ 3 Z^(1/2), measured
ops/x^(1/2) = 3.70, 3.97, 4.21 at x = 1e8, 1e9, 1e10 (k = 4). The repo's swap for m > Z^(1/4) (counting b
under b = (Z/u)/m^2 as a convex curve in m) carries over: the class condition on b splits each curve into k
convex pieces (m in a residue class, b in the matching class), so the same bookkeeping gives about
k^2 x^(5/12) up to logarithms. Not implemented here (argument only).

## 4. Checks

verify.py: D_class vs brute force 100, G_class vs brute force 100, V tower vs brute V 100, V = PP mod 2 100:
400 checks, 0 failures (k = 3, 4, 5, 8). pi(x; k, a) mod 2 vs sieve: 88 checks (k = 3, 4, 8; x = 1e3..1e7 and
random), 0 failures. check.py (sympy primes, plain ints): 60 checks (k = 3, 4, 5, 12), 0 failures; x = 1e8,
k = 4, both classes agree with the sieve.

## 5. Consequence for the locator (derived)

Two class parities give 2 bits per height y: the parity of the primes = 1 and = 3 mod 4 in (p, y]. They do
not give the count mod 4 (pi_1 + pi_3 mod 4 needs pi_1 and pi_3 mod 4). For the wheel locator the candidates
already carry their class, so a class parity flips exactly at the candidates of that class: querying class a
at the first candidate of class a decides it; each candidate still needs one query, now of a class parity
instead of the full parity. Queries per prime unchanged (1/s_z); the per-query cost is the class count's. No
gain for the gap problem. What is new: pi(x; k, a) mod 2 as an exact candidate-free quantity below x^(1/2)
(x^(1/2) implemented, x^(5/12) by the repo's swap), hence the parity of the Chebyshev race count
pi(x;4,1) - pi(x;4,3) only trivially, and the parities of the race's two legs separately.
