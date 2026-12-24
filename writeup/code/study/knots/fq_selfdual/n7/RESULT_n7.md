# n = 7 self-dual pair term in F_q[t] (fork, 24 Dec 2026, 15:00 UTC)

Method: Theorem 2 of KNOTS 9ee, Pi(7,7) = (q-1) W(4) - A(5) - A(6), with Pi(7,0..2) from the vanishing of character sums for conductors of degree <= 2, Pi(7,3), Pi(7,4) from elliptic traces (7 S = -(a^7 - 7qa^5 + 14q^2a^3 - 7q^3a) - [1 if quartic] - c_g, c_g = sum_c chi(g(c))), Pi(7,5), Pi(7,6) from genus-2 point counts over F_q and F_{q^2} (Newton for the 7th power sum of the four inverse roots; trivial zero for sextics; squares of irreducible cubics excluded). Code `n7.py`, logs `n7_q*.log`.

Validation: q = 3: Pi(7,3..7) = -3600, -10800, -27216, -64368, 11760, all equal to the direct enumeration (fq_recursion_q3.log). q = 5: Pi(7,3) = -818400 by slow enumeration (`check_q5_d3.log`) = point-count value. Pi(7,4) = q Pi(7,3) exactly at every q (the quartic family's trace distribution is q times the cubic one).

| q | Pi(7,3) | Pi(7,5) | Pi(7,6) | Pi(7,7) | ku | f = 1 + ku | q f |
|---|---|---|---|---|---|---|---|
| 3 | -3600 | -27216 | -64368 | 11760 | 735/4043 | 1.181796 | 3.545 |
| 5 | -818400 | -11743200 | -57852000 | -49749840 | -345485/691858 | 0.500642 | 2.503 |
| 7 | -27125280 | -751216032 | -5112876384 | -7754074848 | -188467097/288352797 | 0.346401 | 2.425 |
| 11 | -2452282800 | -170915065200 | -1913760248400 | -5635545513840 | -7827146547/9785334685 | 0.200115 | 2.201 |
| 13 | -12379966560 | -1337605996896 | -17341574616288 | -61500562783920 | -427087241555/515093447802 | 0.170855 | 2.221 |
| 17 | -202752760320 | -33162483128832 | -567814239926784 | -2831638617471168 | -1638679755481/1871613197896 | 0.124456 | 2.116 |

(Pi(7,4) = q Pi(7,3). q = 19 exceeded the 1500 s limit for the sextic family; not computed.)

Smooth part. Least squares f = c/q + d/q^2 + e/q^3 on q >= 5: c = 1.75, d = 6.8, e = -15.4, residuals <= 0.004; with c = 2 fixed: d = 3.09, e = -2.70, residuals <= 0.0055, i.e. q^2 * residual = -0.04, +0.27, -0.63, -0.01, -0.97 (q = 5..17). The data are consistent with c_7 = 2 (and with 1.75; a 1/q^2 modular wobble of size about 1/q^2 prevents a sharper statement without the exact formula). The quantity q^2 (f - 2/q - 2/q^2) is +0.52, +0.97, +0.21, +0.87, -0.03 at q = 5, 7, 11, 13, 17: order one, both signs: the genus-2 (Siegel) and weight-12/16 terms. No closed form attempted: Pi(7,3) alone needs tr T_q on S_12 and S_16 with polynomial coefficients (14th moment), and Pi(7,5), Pi(7,6) need the genus-2 dictionary; with 6 primes no fit is identifiable.

Correction to 9ee: the n = 3 closed form expands as f(3; q) = (2q^3 + q + 3)/(q^4 - q^3 - q^2 - 2q + 3) = 2/q + 2/q^2 + 5/q^3 + 14/q^4 + ..., so c_3 = 2, not 3 (`c3_series.log`). With c_5 = 2 (Theorem 3: 2/q + 2/q^2 + 4/q^3) and the n = 7 data, the leading self-dual correction is 2/q for every n computed; the second coefficient is 2 at n = 3 and 5.

Hecke eigenvalues for later fits (`tau16.log`): tau16(p) of Delta E_4 (16.1.a.a): 216, -3348, 52110, 2822456, 20586852, -190073338, 1646527986, 1563257180, 9451116072 for p = 2..23.
