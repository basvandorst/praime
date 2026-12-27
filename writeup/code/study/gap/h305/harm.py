import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from xl import xlevel

TWO_PI = 2.0 * math.pi

def tm(u, M):
    """|T_m| for m = 1..M, u the phase arguments (mod 1 irrelevant)."""
    ang = TWO_PI * np.mod(u, 1.0)
    out = np.empty(M)
    for m in range(1, M + 1):
        t = m * ang
        out[m - 1] = math.hypot(np.cos(t).sum(), np.sin(t).sum())
    return out

def one(Y, M=2000, Mint=64):
    d = xlevel(Y)
    X = d['X']
    u = d['u'][d['narrow_x']]
    N = u.size
    T = tm(u, M)
    S2 = float((T ** 2).sum())
    sq = math.sqrt(N)
    # P4: full interval, no narrow restriction, phase m*Y/x -> m*(Y mod x)/x exactly
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    frac = (Y % xs) / xs
    I = tm(frac, Mint)
    pred = np.sqrt(np.arange(1, Mint + 1)) * Y ** 0.25
    rat = I / pred
    ms = np.arange(1, Mint + 1)
    expo = float(np.polyfit(np.log(ms), np.log(I), 1)[0])
    return dict(Y=Y, N=N, sqrtN=sq,
                med_T_hi=float(np.median(T[999:2000]) / sq),
                flat=float(np.median(T[999:2000]) / np.median(T[199:400])),
                T1=float(T[0]), T1_over_floor=float(T[0] / sq),
                maxT_over_floor=float(T[3:].max() / sq),
                R_diag=S2 / (M * N),
                I_med_ratio=float(np.median(rat)), I_exp_in_m=expo,
                I_1=float(I[0]), I_1_over_Y14=float(I[0] / Y ** 0.25),
                W_over_Y13=float((T / (math.pi * np.arange(1, M + 1))).sum() / Y ** (1 / 3)))

res = [one(Y) for Y in (10**8, 10**9, 10**10)]
print(json.dumps(res, indent=1))
json.dump(res, open('harm.json', 'w'), indent=1)
