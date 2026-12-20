# Experiment N, part 3: the golden law on the irreducibles themselves (registered 2026-12-16, before counting)

From N6 (exact): for a quartic prime P and a faithful character chi of (F2[t]/P)^* = F16^*, the two zeros satisfy
rho1 = zeta_5^(+-e) rho2, with e = 1 for chi^j, j = +-1 mod 5, and e = 2 for j = +-2 mod 5. Hence
n pi(n;chi) = -rho2^n (1 + zeta_5^(e n)) + O(2^(n/4)), so |pi|^2 n^2 / 2^n -> |1 + zeta_5^(e n)|^2, which is
4 (5 | n), golden^2 = 2.618 or golden^-2 = 0.382 otherwise.

Let N_r = #{f irreducible, deg f = n, f = r mod P}, and D_n = sum over the 8 faithful chi of |sum_r N_r chi(r)|^2,
split into D_n(e=1) and D_n(e=2) (4 characters each). Prediction, for each of t^4+t+1, t^4+t^3+1,
t^4+t^3+t^2+t+1 and every n = 12..26:

    n^2 D_n / 2^n = 32 if 5 | n, else 12;
    n^2 D_n(e=1) / 2^n = 16 (5 | n), 4 golden^2 = 10.472 (n = +-1 mod 5), 4 golden^-2 = 1.528 (n = +-2 mod 5),
    and D_n(e=2) the same with the roles of +-1 and +-2 swapped.

**N7 (binding):** every one of these numbers within 5 percent (relative) for n >= 16, within 15 percent for
n = 12..15 (the O(2^(n/4)) Mobius terms). Counting is direct (sieve of irreducibles), no zeros, no twins.
