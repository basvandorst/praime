"""h229, out of directive scope but decisive for the ladder's accounting: on a piece whose
length is set by Taylor error < 1 (the definition used in sections 261/266/268/270), how often
does floor(P(t)) differ from floor(Y/(x0+t))?  Those t are a THIRD correction set, additional
to the M harmonics and the 2N/M near-integer points."""
import json
from math import isqrt
from fractions import Fraction

def piece(Y, theta, d=2):
    x0 = int(round(Y ** theta)) + 1
    return x0, max(int((x0 ** (d + 2) / Y) ** (1.0 / (d + 1))), 4)

rows = []
for k, th, d in [(10, 0.42, 2), (10, 0.5, 2), (12, 0.5, 2), (14, 0.5, 2),
                 (12, 0.5, 3), (14, 0.5, 3)]:
    Y = 10 ** k + 7
    x0, ell = piece(Y, th, d)
    N = ell
    diff = 0
    for t in range(N):
        # exact floor of the degree-d Taylor polynomial, rational arithmetic
        P = sum(Fraction((-1) ** j * Y, x0 ** (j + 1)) * t ** j for j in range(d + 1))
        if P.numerator // P.denominator != Y // (x0 + t):
            diff += 1
    rows.append(dict(Y=Y, theta=th, d=d, x0=x0, ell=ell, n_floor_diff=diff,
                     frac=diff / N, over_sqrtN=diff / isqrt(N)))
    r = rows[-1]
    print(f"Y=1e{k}+7 th={th} d={d}: ell={ell} | floor mismatches={diff} "
          f"({diff/N:.3f} of the piece, {diff/isqrt(N):.2f} x sqrt(ell))", flush=True)
json.dump(rows, open("floordiff.json", "w"), indent=1)
