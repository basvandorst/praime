# Loops 293-296: prime powers in a window counted mod 3 (fork H17)

Files: `win3.py` (count), `check_win3.py` (independent check, plain integers + sympy), `PREDICTION.txt` (sha `PREDICTION.sha`, 11:21:19 UTC, before any 1e12 run), `ops_small.txt`, `ops_1e12.txt`, `winpar_1e12.txt`, `check_output.txt`.

**Identity (proved, checked).** 3^omega has local factor (1+2T)/(1-T), d_3 has (1-T)^(-3), so 3^omega = d_3 * g with g supported on m = s^2 t^3 (s, t squarefree, coprime), g(m) = (-3)^omega(s) 2^omega(t). With 3^omega(n) mod 9 = [omega=0] + 3[omega=1]:
sum_{n in (p,p+h]} 3^omega(n) = sum_m g(m) T3((p/m, (p+h)/m]) == 3 PP(p,p+h] (mod 9).
T3 of a window is summed over its smallest coordinate a <= Q^(1/3) (3E + 3F + G, E a 2-d shell by D-differences); rows with equal floors vanish. Theorem A mod 9 greedy multiplicities for 3^omega: m_1 = 3, m_2 = 6, m_3 = 2, m_4 = 6, ... (the d_3 * g form is the usable one). Why three linear coordinates are forced: f(pq) = f(p)^2 must vanish mod 9, so 3 | f(p), m_1 in {3, 6}; mod 4 the same argument allows f(p) = 2, which is the symmetric pair of the parity tower. **Checks:** identity for all n <= 3000; T3 on 400 windows; PP mod 3 on 410 windows (1e5, 1e8, 1e9: 0 mismatches) + 80 windows (independent script, 1e7-1e8: 0) + P4 below.

**Cost law (coordinate choice).** A window pins one coordinate. Mod 2 pins the square coordinate (sqrt(h) rows, one D_2 each): x^(1/3) h^(1/6). Mod 3 pins the smallest linear coordinate (h rows, one D_2 each): x^(1/3) h^(2/3), or the powerful coordinate (T3 at x^(5/9)): the linear choice wins iff h < x^(1/3). The guessed x^(1/3) h^((m-1)/3) is right for m = 3 and wrong for m = 2 (1/6, not 1/3).

**Registered test at 1e12** (ops in hull units; parity oracle = h13 winpar):

| x | h | mod-3 ops | ops/(x^(1/3) h^(2/3)) | parity ops |
|---|---|---|---|---|
| 1e9 | 20 / 1000 | 1.38e6 / 9.49e6 | 188 / 95 | |
| 1e10 | 20 / 1000 | 3.38e6 / 3.07e7 | 213 / 143 | |
| 1e11 | 20 / 1000 | 8.72e6 / 8.86e7 | 255 / 191 | |
| 1e12 | 5 / 20 / 1000 | 6.09e6 / 2.44e7 / 2.43e8 | - / 331 / 243 | 1.20e6 / 1.60e6 / 3.09e6 |

P1 ops(1e12)/ops(1e11) at h = 1000 = 2.74, predicted [2.0, 2.6]: **failed**. P2 ops(h=1000)/ops(h=20) at 1e12 = 9.94 in [4, 11]: held. P3 243, predicted [80, 130]: **failed**. P4: held, 10 windows h = 1000 at 1e12 agree with sympy (0 mismatches; total 510 windows checked, 0 wrong). Cause of P1/P3: the repo's hull routine D(Y) costs Y^(1/3) ln Y, not Y^(1/3) (measured ops/Y^(1/3) = 9, 11, 14, 17, 20, 23, 26, 30 for Y = 1e5..1e12), a factor my model left out; the h-exponent (P2) is as derived. Honest law: ops ~ x^(1/3) h^(2/3) ln x.

**Locator verdict.** Per gap at 1e12 (mean gap 27.6): wheel + parity: 0.153 g = 4.2 queries x ~1.4e6 = 6e6 ops. Mod-3 oracle on length-5 windows (count exact since 3 primes need diameter 6): g/5 = 5.5 queries x 6.09e6 = 3.3e7 ops, i.e. 5.6 times slower; on wheel windows with 2 rough offsets (length ~13): 2.1 queries x ~2e7 = 4e7, 7 times slower. Mod 3 gives log2(3) bits per query but pays h^(2/3) and a constant ~15 against h^(1/6): **it does not beat wheel + parity**. Only route left for a mod-3 gain: a mod-9 identity with two linear coordinates, which the 3 | f(p) argument rules out for multiplicative f.
