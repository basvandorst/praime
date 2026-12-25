# Information budget of the next gap (rung A part 2, loops 190-193, fork gapA2)

Notation: x the place, L = ln x, z a sieve level, u = ln x / ln z, "z-rough" = no prime factor <= z.
K_z(p) = rank of the next prime among the z-rough integers after p (K_z = 1: the first admissible
offset is prime). Given p mod z#, g and K_z determine each other (proved: the rough pattern after p is a
function of p mod z#).

## 1. Entropy and the saturation curve

1. (proved) H(g) = H(g | p mod z#) + I(g ; p mod z#) and H(g | p mod z#) = H(K_z | p mod z#) <= H(K_z).
2. (classical, Buchstab) the density of z-rough integers near x is omega(u)/ln z, omega the Buchstab
   function (omega = 1/u on [1,2], (u omega)' = omega(u-1), omega -> e^-gamma). So a z-rough integer
   near x is prime with probability
       s_z = 1/(u omega(u)) = prod_{l<=z}(1-1/l)^-1 * [e^-gamma/omega(u)] / L      (s_z = 1 for u <= 2).
   For z fixed this is the Mertens form e^gamma ln z / L; the bracket repairs the factor e^gamma/2 = 0.89
   that the naive product leaves at z = sqrt x. Checked on [4.2e6, 4.4e6): closed form vs the exact rough
   count agrees to 0.3 % for z up to x^(1/2.2).
3. (heuristic = thinning rule; Hardy-Littlewood for z fixed) successive z-rough integers after p are
   prime independently with probability s_z. Then K_z is geometric, independent of the residues, and
       R(z) := H(g | p mod z#) = h(s_z)/s_z bits,  h(s) = -s log2 s - (1-s) log2(1-s),
   about log2(e/s_z) = log2(e L) - log2(e^gamma ln z) for small s_z (Cramer's log2(e L) minus the bits
   the residues supply).
4. (proved) at z >= sqrt(p + g): rough = prime, K = 1, R = 0. For 2 <= u <= 3: u omega = 1 + ln(u-1), so
   R(z) = h(s)/s with s = 1/(1 + ln(u-1)): the curve reaches 0 exactly at u = 2 with infinite slope in u.
   In between the remaining bits are those of the semiprime-type composites q1*q2 with q1, q2 > z.
5. I(z) = H(g) - R(z). H(g) itself: the model marginal (average of the geometric law over the admissible
   patterns), obtained from sieve-free fakes (199-rough integers kept with probability s_199).
   Numbers at x = 4.3e6: H(g) = 4.20 (Cramer bound 5.38), R(7) = 3.02, R(31) = 2.30, R(199) = 1.53,
   R(997) = 0.75, R(sqrt) = 0. The residues to 31 give 1.9 of the 4.2 bits; the last 2.3 bits sit in
   the primes between 31 and sqrt x, half of them above x^0.3.

## 2. Other features given p mod z#

(a) previous gap. In the level-z model the backward and forward thinnings are independent given the
residues, so I(g_prev ; g | p mod z#) = 0 at the model level, although unconditionally g_prev says a lot
(g_prev mod 3 fixes p mod 3: the Lemke Oliver-Soundararajan bias). What remains is the Hardy-Littlewood
triple factor of the primes l > z: p - a prime excludes p = a mod l, which raises the hazard of the
offsets d = -a mod l by (l-1)/(l-2) and lowers the others by O(1/l^2). First order (derived, HL):
    Var_a log P_a(K = k) = (1/l^3)[1 + (k-1) s^2/(1-s)^2],  E(k-1) = (1-s)/s,
    I(g_prev ; g | p mod z#) = sum_{l>z} 1 / (2 ln2 (1 - s_z) l^3)  bits.
At x = 6.1e6: 0.0114 (z = 3), 0.0018 (z = 7), 0.00012 (z = 31), 0.000004 (z = 199). First order only:
at z = 3 the l = 5 term has epsilon = 1/3; the fakes give 0.014-0.023 there. Sum over l > z of 1/l^3 is
about 1/(2 z^2 ln z): the previous gap is worth about 1/(2.8 z^2 ln z (1-s)) bits beyond level z.
(b) Legendre symbols (p/k), k odd squarefree fixed just above the cell: a character of p mod k; for
l | k, l <= z it is a function of the residues; for composite k with a prime factor > z the product of
symbols is uniform given any one factor's class, so it carries nothing about p mod l (derived); for k = l
prime the bound is the same 1/(2 ln2 (1-s) l^2)-type term with l ~ x: < 1e-12 bits. Prediction: 0.
(c) zeros: the explicit formula turns the first J zeros into a relative density modulation
delta(x) = -2 sum_j cos(gamma_j ln x)/sqrt x of variance 2J/x; a rate modulation delta is worth
delta^2/(2 ln 2) bits per gap. J = 50: 1.2e-5 bits at 6.1e6, 3.6e-8 bits at 2e9. Prediction: 0 at any
reachable noise. (To pin one gap from zeros one needs height T ~ x/g, rung D.)

## 3. Estimator
Target K_z (capped at its 99 % quantile + 1). Feature F discrete. Random half split, cross-fitted:
conditional table P(K | F) from one half, shrunk to the marginal with weight 20, scored against the
marginal table on the other half; gain in bits per gap. Null: the same with F permuted (40 times).
Statistic: excess = gain - null mean (the null mean is the over-fit cost, negative). Prediction of the
excess: the same pipeline on 12 sieve-free fake sets of the cell (no prime of the cell used).
Limit of the estimator: it measures I(F ; K_z), not the interaction of F with single residue classes.
