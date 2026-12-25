# Parity of the prime-power count in a window, split by the residues of p (fork gapH5, loops 246-247)

W = (p, p+h], PP(W) = number of prime powers in W. z = sieve level, z^2 < p.

1. (proved; README identity 1) V(x) = #{u<v, gcd(u,v)=1, uv<=x} = sum_{2<=n<=x} 2^(omega(n)-1), odd exactly at omega(n)=1.
   So PP(W) ≡ C(W) := #{u<v coprime, uv in W} (mod 2).                                   [check (A): 400/400]
2. (proved; Möbius over squares) C(W) = sum_e mu(e) S_e, S_e = #{a<b : p < e^2 ab <= p+h}; mod 2 the weights are |mu(e)|
   (the engine's tower iterates this).                                                      [checks (B),(B'): 400/400]
3. (proved) Split C(W) by the small factor. For n in W let u be a unitary divisor (gcd(u, n/u) = 1) with u < sqrt n.
   C(W) = C_small + C_large, C_small = #{(n,u): u <= z}, C_large = #{(n,u): z < u < sqrt n}.
   C_small depends only on h and on p mod u^2 for u <= z: n = p+d is divisible by u iff (p mod u^2 + d) ≡ 0 mod u,
   and gcd(u, n/u) = 1 is read from (p mod u^2 + d) mod u^2. Hence
       PP(W) ≡ R_z(p mod lcm(u^2 : u <= z), h) + #{(n, u): n in W, z < u < sqrt n, u unitary divisor of n}   (mod 2),
   R_z explicit, O(z h) operations given the residues.                                     [check (C): 400/400]
   Note: p mod z# alone gives the squarefree u; the full statement needs p mod u^2 for every u <= z.
   Interpretation of the second term for a z-rough n: it is 2^(omega(n)-1) - 1 (u = 1 is in the small part), so a rough
   prime or prime power contributes 0 and a rough semiprime contributes 1. For n with a small factor it counts the
   unitary splits with both halves above z.
4. (derived; divisor-sum averages) Shell points (a<b, ab in W): (h/2) ln x to leading order; those with a <= z: h ln z;
   fraction 2 ln z / ln x, which is 5/6 at z = x^(5/12). Points with a > z: h (ln sqrt x - ln z) = h ln x (1/2 - theta)
   at z = x^theta, = h ln x / 12 at theta = 5/12.
5. (derived; Buchstab) Points with a > z and n z-rough: such n has no factor <= z and a split with both halves > z,
   so it is a semiprime with exactly one split. Their number per window is h (u omega(u) - 1)/ln x with u = ln x/ln z,
   omega(u) = (1 + ln(u-1))/u for 2 <= u <= 3; at u = 12/5: 0.337 h / ln x, about 0.34 per window of length ln x.
6. Measured (shell.py, 300 windows of length round(ln x) after random primes in [x, 2x], z = round(x^(5/12))):
   x = 1e8:  total 181.3 (leading order 165.8), a<=z 149.6, a>z 31.7 (27.6), fraction 0.825 (0.833), rough 0.360 (0.329)
   x = 1e9:  total 236.6 (217.6), a<=z 195.7, a>z 40.9 (36.3), fraction 0.827 (0.833), rough 0.303 (0.341)
   x = 1e10: total 291.2 (264.8), a<=z 242.1, a>z 49.2 (44.1), fraction 0.831 (0.833), rough 0.333 (0.336)
   The totals exceed the leading order by 6-9 %: the next term of the divisor average (2 gamma - 1 = 0.154 per ln)
   and the sampling range [x, 2x] (ln 1.5 x) explain about half; the rest is the window-length discreteness. The
   fractions and the rough counts agree. In every window the rough shell points equal the rough composites (one
   split each), as derived.
