# X28: theoretical value of the linear-term constant K (no fitting)

Status: post hoc relative to X23's data. This checks a frozen constant against theory. It is not a new blind test.
Written 2026-12-18, about 04:25 UTC. Files: kth.py (character sums), kassemble.py (assembly, output in
kassemble_out.txt), zcheck.py (direct zero-sum check, output in zcheck_out.txt), charsums.json.

## Result

| Q0 | K_th (this work) | I = 2 shortcut (wrong) | X15 training mean (16 x >= 2^20) | median | se | (mean - th)/se |
|---|---|---|---|---|---|---|
| 2 | 0.1848 | 0.1848 | 0.1600 | 0.126 | 0.030 | -0.84 |
| 6 | 0.3747 | 0.3777 | 0.4086 | 0.326 | 0.072 | +0.47 |
| 30 | 0.7114 | 0.7309 | 0.7553 | 0.689 | 0.094 | +0.47 |
| 210 | 1.2062 | 1.4052 | 1.2587 | 1.162 | 0.104 | +0.50 |
| 2310 | **1.7710** | 2.3610 | 1.8247 (frozen) | 1.705 | 0.111 | +0.48 |

Other samples at Q0 = 2310: X15 blind 4 x mean 1.723; X23 blind 6 x mean 1.947; all 26 x pooled 1.837.
Theory agrees with every sample to within 1 naive se. The five Q0 rows are strongly correlated (same x, shared zeta and
small-conductor zeros), so they are not five independent confirmations. Q0 = 2 reproduces X15's independent
random-phase value 0.1846, which confirms the normalisation.

## Derivation

Delta_a(t) = (1/phi) sum_chi conj chi(a) psi'(t, chi). Summing the coprimality indicators over a gives
c_chi(h) = sum_a 1{(a+h,Q0)=1} conj chi(a). For chi induced by a primitive chi* mod q* (odd, squarefree, q* | Q0/2), the
local factors are -conj chi_p(-h) 1{p does not divide h} for p | q*, and (p-1 if p | h, else p-2) for odd p not dividing
q*. The a - h sum is chi(-1) c_chi(h). So per zero rho of L(s, chi*):

    E_lin(h) contribution = (Q0/phi^2) c_chi(h) (-x^rho/rho) [ (1-u)^rho + s (1 - u^rho) ],  u = h/x,  s = chi(-1).

GRH with random independent phases (LI) gives E[E_lin(h)^2] as the diagonal sum. Summing over even h < x (that is
(x/2) int_0^1 du, with h uniform mod each odd p) gives

    K = (1/2) (Q0/phi^2)^2  sum_{q* | Q0/2} W(q*) sum_{chi* prim mod q*} S(chi*),
    W(q*) = prod_{p | q*} (p-1)/p * prod_{odd p | Q0, p not dividing q*} [(p-1)^2 + (p-1)(p-2)^2]/p,
    S(chi) = sum_rho I(rho)/|rho|^2,
    I(rho) = int_0^1 |(1-u)^rho + s(1-u^rho)|^2 du = 2 - 2(1-s) Re 1/(rho+1) - s pi(1/4+g^2)/cosh(pi g).

I(rho) is checked against numerical quadrature to 1e-6. I tends to 2 for large g, but the low zeros dominate for large
conductors: I(0) = 2 - pi/4 for even and 0.12 for odd characters. Closed forms, exact under GRH (Hadamard product,
functional equation, Weil explicit formula), with R(s) = Re xi'/xi(s, chi) = (1/2)log(q/pi) + (1/2)digamma((s+a)/2) +
Re L'/L(s, chi):

* sum_rho 1/(g^2 + c^2) = (1/c) R(1/2 + c), so sum 2/|rho|^2 = 4R(1) and the 1/(rho+1) term uses R(1) and R(2);
* T = sum_rho pi sech(pi g) = (1/2)log(q/pi) + (1/2) int sech(pi t) Re digamma((1/2+a+it)/2) dt + 2 sum_{k>=0} (-1)^k Re L'/L(1+k, chi);
* even chi: S = 4R(1) - T;   odd chi: S = 2R(2) - 2R(1) + T;   chi0 (zeta): S = 2(2 + gamma - log 4 pi) = 0.09238.

L'/L(1) and L'/L(2) come from Hurwitz zeta (Euler-Maclaurin, value and s-derivative), and L'/L(k >= 3) from the Dirichlet
series. All 480 primitive characters with conductor dividing 1155 take 10 s in pure Python. The numerical error of K_th
is below 1e-4.

Independent check (zcheck_out.txt): I computed the zeros of L(s, chi) directly for q = 11 (odd, real), q = 7 (odd,
complex) and q = 55 (even, complex), summed I/|rho|^2 over the zeros up to height 25-30, and added a smooth tail. The
sums match the closed form S to 0.0005, 0.003 and 0.006. These gaps equal the tail-estimate error, which shows up
identically in the 4R(1) check. An earlier error in my odd-character formula was caught by this check and fixed before
the table above.

Breakdown at Q0 = 2310 (contribution to K by conductor): 1: 0.212, 3: 0.170, 5: 0.190, 7: 0.183, 11: 0.163, 15: 0.143,
21: 0.127, 33: 0.104, 35: 0.119, 55: 0.092, 77: 0.076, 105: 0.063, 165: 0.048, 231: 0.038, 385: 0.031, 1155: 0.014.

## Implication for c and for the X23 verdict

* dK = K_th - K_frozen = 1.7710 - 1.8247 = -0.054 (-0.5 naive se). The frozen K is consistent with theory and slightly
  high.
* Every c_corr shifts by 0.4346 dK = -0.023, so the weighted corrected c becomes 2.638 +- 0.066 (stat). 3 lies 5.5 sigma
  away.
* chi2(M_const) rises from 30.6 to about 34.5. This is linear interpolation in X27's table between K = 1.705 (39.2) and
  1.825 (30.59), not a recomputation. M_ab2 stays near 3.8 (K-invariant, per X27).
* Rescuing c = 3 needs K >= 2.069 (+0.30, that is +17 percent over theory) to stop the rejection, and K >= 2.147 for
  UNDECIDED. Theory excludes both. The naive "I = 2" shortcut (sum 2/|rho|^2, ignoring that most of the 1/|rho|^2 weight
  of large-conductor L-functions sits on zeros with g < 1) gives 2.361, which would have flipped the verdict. The
  low-zero correction is essential, and it is verified by the direct zero sums.
* So the X23 rejection of c = 3 does not rest on the frozen K being too low. With K fixed by theory, the K common mode in
  X27's GLS (sigma_K 0.111) has no basis as a free systematic. The other correlated terms X27 flagged (common T4 bias,
  theory term, hl17 se scaling) are untouched by this work and remain the open part of the error budget.

## Rigorous vs heuristic

* Rigorous given GRH: the closed forms for sum_rho 1/(g^2+c^2) and sum_rho sech(pi g), hence S(chi) and the diagonal
  sum. The numerics are validated by direct zero computation and by T being about 0 for q = 3 and 5 (no low zeros), as
  it must be.
* Heuristic: that the mean of V D/x^2 equals the random-phase diagonal. This needs LI, and the mean is a long-run
  logarithmic mean. A finite set of x can deviate a lot, because nearly coincident low zeros of different L-functions
  beat slowly in log x. That explains the 24 percent per-x scatter and probably a larger effective se than 0.111.
  Lower-order terms are neglected: imprimitive prime powers, the constants in the explicit formula, and small-h edge
  effects, all relatively O(log^2 x / x).
* Not checked: an exact recomputation of X27's chi2 and GLS at K = 1.771. The 34.5 above is interpolated.
