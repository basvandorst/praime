# Base-field windows in F_p[t] as an algorithm (loops 226-228, fork gapG1, 25 Dec 2026, 09:39-10:06 UTC)

Window W(g) = {g + s : s in F_p}, deg g = n, p > n. chi = quadratic character, D(s) = disc_x(g + s), r_s = number of roots.

n = 3 (proved; closed form). Depress g to x^3 + P x + Q. D(s) = -4P^3 - 27(Q+s)^2.
  P != 0: z = 1 + chi(-3P) ramified s; N12 = (p - z + chi(-3))/2; N111 = (p - N12 - 2z)/3; Nsq = (p - z - chi(-3))/2;
          irreducibles = Nsq - N111.     P = 0: 2(p-1)/3 if p = 1 mod 3, else 0.
  Uses: sum_s chi(quadratic) = -chi(lead); roots: sum_s r_s = p. Cost O(log p).
n = 4 (proved identity; checked). On unramified s: 4[irr] = (2 - r_s)(1 - chi(D(s))); ramified s are never irreducible.
  4 N = 2(p - z) - 2 sum_s chi(D(s)) - sum_{s unram} r_s + sum_a chi(E(a)) [g'(a) != 0],
  D cubic in s (elliptic curve y^2 = D(s)), E(a) = disc_x((g(x) - g(a))/(x - a)) sextic in a (genus 2 curve y^2 = E(a)).
Half window (s a nonzero square), n = 3: weights (1 + chi(s))/2 add sums of chi(s D(s)), chi(-g(a)) (elliptic) and
  chi(-g(a) E(a)) (genus 2).

Checks: verify_output.txt (PARI enumeration): n=3 full 200, n=3 half 200, n=4 full 200 windows, p <= 10^4, 0 failures;
first run (seed 1) also n=3 full 200, half 100, n=4 full 200, 0 failures; big_output.txt 300 more, 0 failures;
check_output.txt (no PARI): n=3 closed form 456 windows, n=4 identity 1245 polynomials, 0 failures.
Full enumeration check at p = 1000003: n=3 and n=4 both equal (timing_output.txt).

Timing: n=3: < 1 ms up to p ~ 1e60, 23 ms at 1e200 (enumeration at 1e6: 2.6 s).
n=4: elliptic part by PARI ellap (SEA): 0.13 s at 1e18, 0.24 s at 1e30. Genus-2 part: PARI hyperellcharpoly is usable
only to p ~ 1e4 here (3.4 s; stack overflow at 1e6); above that the code uses a NAIVE O(p) numpy sum as stand-in
(0.06 s at 1e6, 1.1 s at 1e7). Literature cost of a genus-2 count: p^(1/2+o(1)) (Harvey) or polylog (Gaudry-Schost);
not implemented. So "n = 4 below p" is implemented only in its elliptic half.

Sub-windows (subwin_output.txt): for an interval s in [0, S) the incomplete sum of chi(D(s)) by Fourier completion
needs a constant share of all p frequencies (median 0.66, 0.74, 0.62 at p = 1e4, 1e5, 1e6) and each frequency is a
Kloosterman sum K(c, k^2/4) (derived: Gauss-sum expansion of chi). So an interval of length S costs about min(S, p): linear.
Algebraic sub-windows (s = u^k, size (p-1)/k) stay complete sums but on curves of genus ~ k: cost grows with p/h again.
