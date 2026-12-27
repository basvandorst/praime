# P8/P9: Taylor-only exact-match length, exact rationals.
import random, json, math
from fractions import Fraction as F

def taylor_match(Y, x0, d, cap):
    # P(t) = sum_{j<=d} Y*(-1)^j*(t-x0)^j / x0^(j+1)
    coef = [F(Y*(-1)**j, x0**(j+1)) for j in range(d+1)]
    i = 0
    while i <= cap:
        t = x0 + i
        if t*t > Y: break
        v = sum(coef[j]*F(i**j) for j in range(d+1))
        if v.numerator // v.denominator != Y // t: break
        i += 1
    return i   # number of consecutive integers matched from x0

random.seed(11)
out = []
for k in (8, 10):
    Y = 10**k
    A = math.isqrt(Y)
    lo = int(Y**0.40)
    for d in (2, 3):
        pred = Y**(-1.0/(d+2))
        rs, rl = [], []
        for _ in range(40):
            x0 = random.randint(lo, A-1)
            ell_d = (x0**(d+2)/Y)**(1.0/(d+1))
            L = taylor_match(Y, x0, d, cap=int(min(4*ell_d+50, 20000)))
            rs.append(L/(x0*pred)); rl.append(L/ell_d)
        rs.sort(); rl.sort()
        m_s, m_l = rs[len(rs)//2], rl[len(rl)//2]
        out.append(dict(k=k, d=d, med_vs_pred=m_s, med_vs_ell_d=m_l,
                        P8=0.3 <= m_s <= 3.0, P9=m_l < 1.0,
                        lo=min(rs), hi=max(rs)))
        print("Y=1e%-3d d=%d  median L_T/(x0 Y^-1/(d+2)) = %.3f  [%.2f,%.2f]   median L_T/ell_d = %.3f   P8=%s P9=%s"
              % (k, d, m_s, min(rs), max(rs), m_l, out[-1]['P8'], out[-1]['P9']))
json.dump(out, open('pieces.json','w'), indent=1)
print('P8 all:', all(o['P8'] for o in out), ' P9 all:', all(o['P9'] for o in out))
