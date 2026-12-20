import sys, math
from ana2 import load2, raw_indep
from fourier_pred import PAIRS, phi
for f in sys.argv[1:]:
    d = load2(f)
    L = d['L']
    for q, g in PAIRS:
        c, n = raw_indep(d, (q, g))
        ph, ka = phi(q, g, L)
        pred = ka * d['D'] * ph
        noise = math.sqrt(2 * n)
        exc = c - n
        if (q, g) == (5, 7):
            print('C3', L, (q, g), 'PASS' if exc > 3 * noise else 'FAIL', 'excess %.1f noise %.1f' % (exc, noise))
        elif pred >= 10 * noise:
            print('C1', L, (q, g), 'PASS' if pred / 4 <= exc <= 4 * pred else 'FAIL', 'excess %.1f pred %.1f ratio %.2f' % (exc, pred, exc / pred))
        elif pred < 0.5 * noise:
            print('C2', L, (q, g), 'PASS' if abs(exc) <= 5 * noise else 'FAIL', 'excess %.1f pred %.1f noise %.1f' % (exc, pred, noise))
        else:
            print('C-', L, (q, g), 'nc', 'excess %.1f pred %.1f noise %.1f (no claim)' % (exc, pred, noise))
