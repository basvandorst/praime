# gapH142: sensitivity of a(beta') to gamma: sup and L1 of a(.;gamma(1+r)) - a(.;gamma), vs W^2 dgamma and gamma^(-2/3) dgamma.
import sys, json
from ref_vara import a_of
R = float(sys.argv[1]); M = int(sys.argv[2]); rs = [float(v) for v in sys.argv[3:]]
gamma = 4.0 / (R * R); W = int(1.5 * R + 3)
base = [a_of(i / M, gamma, W) for i in range(M)]
res = []
for r in rs:
    g2 = gamma * (1 + r); dg = g2 - gamma
    new = [a_of(i / M, g2, W) for i in range(M)]
    diffs = [abs(new[i] - base[i]) for i in range(M)]
    sup = max(diffs); l1 = sum(diffs) / M
    res.append(dict(r=r, sup=sup, l1=l1, W2dg=W * W * dg, g23dg=gamma ** (-2 / 3) * dg, rho=0.692543094 * gamma ** (1 / 3)))
    print(f"R={R} r={r:g}: sup|da|={sup:.4f} L1|da|={l1:.5f}  W^2 dgamma={W*W*dg:.4f}  gamma^(-2/3) dgamma={gamma**(-2/3)*dg:.5f}  rho={0.692543094*gamma**(1/3):.4f}")
json.dump(res, open(f"gamma_shift_R{int(R)}.json", "w"))
