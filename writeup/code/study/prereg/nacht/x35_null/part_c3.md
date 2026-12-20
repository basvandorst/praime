## Cycle 3: how much of the HL reference hangs on the primes above z (registered 17:26:08; deterministic)
Engine files only, no realisations. d(.) = (all products cut at z) - (full product), constant weight ln x in both,
in percent of D. Part A, W = 2 (ana3.py, 18:09:24):

x = 2^18      z = 1061 (x^0.56)   4243 (x^0.67)   16001 (x^0.78)   131071 (x^0.94)   full product
T4/D             -71.19            -78.19           -82.00           -84.57            -85.19
HL[sum L_2^2]/D   +4.68             +0.51            -2.13            -4.27             -4.81
HLQ_2/D           34.71             31.88            30.70            30.28             30.19
d HLQ_2           +4.52             +1.68            +0.51            +0.09              0
(x = 2^17: d HLQ_2 = +4.51, +1.56, +0.42, +0.10 for z = 719, 2879, 11519, 65521.)

* P3a (d HLQ_2(z_main) in [+1.0, +3.0] percent of D): FAIL, +4.51 and +4.52. The direction is the predicted one, the
  size is not: the bilinear reference at W = 2 moves by 4.5 percent of D between z = x^0.56 and the full product,
  and still by 0.5 percent between z = x^0.78 and the full product.
* The four-point term moves by 14 percent of D and the linear term by 9.5; they cancel to two thirds.
* At the full product HL[sum L_2^2] is NEGATIVE (-4.8 percent of D here, -2.85 W1 with Lambda's weights in X34): the
  formal HL two-point model is not the second moment of any ensemble, so "the HL value of sum Q^2" for the primes
  is a formal number as well, and its distance to any honest finite sieve model is several percent of D at W = 2.

Part B, W = 210 and 2310 (X34's hl3.c with the product cut; x = 8192, z_main = 149; verdict 18:12:23). Reduced and
repaired: my run script had a shell bug (a function overwrote the variable z), so the z-cut runs for W = 210, 2310
were missing; I made those two by hand, and dropped x = 16384 and the cross-term run for time.
    d HL[sum Q_W^2] (z_main - full product) = +4.38 (W = 2), +0.57 (W = 210), +0.40 (W = 2310) percent of D
    (dT4 = +18.9, d HL[sum L_W^2] = +14.6, +18.4, +18.6: at W >= 210 the linear term takes 97 to 98 percent of it).
* P3b (|d| <= 0.35 percent of D at W = 210, 2310): FAIL, +0.57 and +0.40, one x instead of two, cross term ignored.
  The bilinear reference at X34's W is ten times more robust than at W = 2, but it still moves by 0.4 to 0.6 percent
  of D, a third of eps, between a sieve cut at x^0.56 and the full product; with the positive sign, so against an
  honest finite sieve the primes' deficit would be larger, not smaller. At x = 8192 only: I do not know how this
  scales with x.
