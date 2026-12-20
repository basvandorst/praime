# X1b predictions: second blind set (non-dyadic x) and the per-class form test (registered 2026-12-17 09:15 UTC)

Written after PREDICTIONS_x1.md (registered 08:38:32, verdicts P1/P2/P3 all PASS at 2^23..2^25). Model Z_int is
unchanged (c = 3, no refit; the first blind set is not used for anything here). New: three non-dyadic x and a test of
the per-tuple FORM of the excess by splitting the shifts into four classes by (3 | h, 5 | h).

No prime data at x = 10^7, 2*10^7, 3*10^7 has been computed. The engine now pads the FFT to the next power of two
(checked against direct Python at x = 6000: kappa, sum R^2, 2N3 agree to all printed digits). The theory side
(blind2/hl*.txt) was computed before this file.

## Class definitions and training (x <= 2^22, trainc/)

class 0: 3 does not divide h, 5 does not; 1: 5 | h only; 2: 3 | h only; 3: 15 | h. For class C:
res_C = sum_{h in C} E^2 - D_C - 2N3_HL,C - D4_HL,C (D_C the data diagonal of the class, D4 by the same sampling,
per-class ratio estimator), W1_C = 2 sum_{h in C} S(h)^2 (x-h), c_C = res_C / W1_C.
Z_int says c_C = 3 in every class. A diagonal-like excess (res proportional to D_C) would instead give equal res_C/D_C.

Training per class (c_C with MC s.e., and res_C/D_C):

```
16 c0=3.327+-0.056(r/D=0.0932) c1=3.309+-0.093(r/D=0.1235) c2=3.677+-0.142(r/D=0.2059) c3=3.949+-0.291(r/D=0.2945) all=3.614
17 c0=3.418+-0.063(r/D=0.0835) c1=3.106+-0.098(r/D=0.1011) c2=3.350+-0.152(r/D=0.1636) c3=3.341+-0.298(r/D=0.2174) all=3.339
18 c0=3.565+-0.067(r/D=0.0769) c1=3.248+-0.116(r/D=0.0934) c2=3.404+-0.160(r/D=0.1468) c3=3.755+-0.309(r/D=0.2159) all=3.497
19 c0=3.598+-0.075(r/D=0.0688) c1=3.551+-0.128(r/D=0.0906) c2=3.215+-0.168(r/D=0.1230) c3=3.248+-0.339(r/D=0.1657) all=3.345
20 c0=2.908+-0.086(r/D=0.0498) c1=3.117+-0.127(r/D=0.0712) c2=3.120+-0.166(r/D=0.1069) c3=3.197+-0.373(r/D=0.1461) all=3.087
21 c0=2.759+-0.097(r/D=0.0425) c1=2.591+-0.153(r/D=0.0533) c2=3.058+-0.180(r/D=0.0943) c3=3.417+-0.390(r/D=0.1405) all=3.015
22 c0=2.638+-0.096(r/D=0.0368) c1=2.618+-0.171(r/D=0.0487) c2=3.050+-0.192(r/D=0.0851) c3=2.963+-0.428(r/D=0.1102) all=2.893
```

rms(c_C - 3) over 2^18..2^22: 0.418, 0.372, 0.214, 0.411 (classes 0..3); pooled sigma_C = 0.363 (contains MC error,
zero noise and any trend; used as the per-class sigma). (res/D)_3 / (res/D)_0 in training: 2.4 to 3.3.

## Predictions (BLIND)

| x | M0 (HL only) | **Z_int** | W1/D_th | sigma | window Z +- 3 sigma | per-class Z: c_C = 3, window |
|---|---|---|---|---|---|---|
| 1e+07 | 0.21046 | **0.27087** | 0.02013 | 0.00812 | [0.24652, 0.29522] | [1.91, 4.09] |
| 2e+07 | 0.23277 | **0.28799** | 0.01841 | 0.00801 | [0.26398, 0.31201] | [1.91, 4.09] |
| 3e+07 | 0.24583 | **0.29833** | 0.01750 | 0.00791 | [0.27459, 0.32207] | [1.91, 4.09] |

## Verdict rules

* Q1: kappa inside the Z_int window at all three x.
* Q2: all 12 per-class c_C inside [1.91, 4.09].
* Q3 (form): (res/D)_3 / (res/D)_0 > 1.73 at all three x (sqrt(3): the geometric midpoint between the diagonal-form
  value 1 and the W1-form value of about 3 seen in training).
* Q4: mean over the three x of c = (kappa - M0)/(W1/D_th) inside 3 +- 3 x 0.249.
* Gates: sum R = (psi_odd^2 - sum f^2)/2; T3(data) - T3(HL) within 2/sqrt(x).
