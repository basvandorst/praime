"""Oscillation of f_0(r) for the disc over short steps Delta, with exact integer arithmetic.
r^2 = S/Q^2 with Q = 2^16: point (x,y) is inside iff Q^2(x^2+y^2) <= S.
For each sampled r: vertex set V(r), V(r+Delta); gained = |V(r+D) \ V(r)|, lost = |V(r) \ V(r+D)|,
entering = # lattice points with r^2 < x^2+y^2 <= (r+D)^2 (exact count by columns).
Also Weyl sums S_1(r) = sum_{primitive u, |u|<=3R^(1/3)} e(r|u|) and the Kloosterman-twisted
sum K_1(r) = sum e(r|u| N_u/|u|^2) with N_u = -p'/q mod t^2 (as in h41: N_u q = -p' mod t^2).
"""
import sys, json, math, random, time
from math import isqrt, gcd
import numpy as np

Q = 1 << 16

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0:
            h.pop()
        h.append(p)
    return h

def columns(S):
    xmax = isqrt(S) // Q
    Q2 = Q*Q
    return [(x, isqrt(S - Q2*x*x) // Q) for x in range(-xmax, xmax+1)]

def vertex_set(S):
    up = columns(S)
    U = upper_hull(up)
    V = set(U)
    V |= {(x, -y) for (x, y) in U}
    return V, up

def npts(up):
    return sum(2*y + 1 for (x, y) in up)

def S_of(r):
    return int(round(r*r*Q*Q))

def prim_dirs(U):
    us = []
    for q in range(0, U+1):
        for p in range(-U, U+1):
            if q == 0 and p <= 0: continue
            if q*q + p*p > U*U or q*q + p*p == 0: continue
            if gcd(q, abs(p)) != 1: continue
            us.append((q, p))
    return us

def N_of(q, p):
    # N q = -p mod t^2, t^2 = q^2+p^2 ; gcd(q, t^2) = 1 since gcd(q,p)=1 and q^2+p^2 shares no odd prime with q... (gcd(q,q^2+p^2)=gcd(q,p^2)=1)
    t2 = q*q + p*p
    return (-p * pow(q, -1, t2)) % t2 if q != 0 else 0

def main():
    R = int(sys.argv[1]); nr = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    random.seed(seed)
    R13 = R ** (1/3)
    deltas = [0.25 / R13, 0.05 / R13, R ** (-2/3)]
    U = int(3 * R13)
    us = prim_dirs(U)
    tq = np.array([u[0] for u in us], float); tp = np.array([u[1] for u in us], float)
    t = np.sqrt(tq*tq + tp*tp)
    Nn = np.array([N_of(q, p) for (q, p) in us], float) / (t*t)
    out = dict(R=R, n=nr, deltas=deltas, U=U, ndirs=len(us), rows=[])
    t0 = time.time()
    for i in range(nr):
        r = R * (1 + random.random())   # r in [R, 2R]
        V0, up0 = vertex_set(S_of(r)); n0 = npts(up0)
        row = dict(r=r, f0=len(V0), d=[])
        for D in deltas:
            V1, up1 = vertex_set(S_of(r + D)); n1 = npts(up1)
            gained = len(V1 - V0); lost = len(V0 - V1); entering = n1 - n0
            row['d'].append(dict(f0=len(V1), gained=gained, lost=lost, entering=entering))
        ph = r * t
        S1 = np.exp(2j*np.pi*ph).sum()
        K1 = np.exp(2j*np.pi*(ph*Nn)).sum()
        row['S1'] = abs(S1); row['K1'] = abs(K1)
        out['rows'].append(row)
        if i % 100 == 0:
            print(i, round(time.time()-t0), flush=True)
    # summary
    summ = dict(R=R, n=nr, ndirs=len(us), sqrt_ndirs=math.sqrt(len(us)))
    f0s = np.array([x['f0'] for x in out['rows']])
    summ['f0_mean'] = float(f0s.mean()); summ['f0_sd'] = float(f0s.std())
    summ['f0_over_r23_mean'] = float(np.mean([x['f0']/x['r']**(2/3) for x in out['rows']]))
    for k, D in enumerate(deltas):
        df = np.array([x['d'][k]['f0'] - x['f0'] for x in out['rows']])
        lost = np.array([x['d'][k]['lost'] for x in out['rows']])
        ent = np.array([x['d'][k]['entering'] for x in out['rows']])
        gained = np.array([x['d'][k]['gained'] for x in out['rows']])
        ratio = lost / np.maximum(ent, 1)
        summ[f'delta{k}'] = dict(Delta=D, Delta_R13=D*R13, max_abs_df=int(np.abs(df).max()),
                                 sd_df=float(df.std()), mean_abs_df=float(np.abs(df).mean()),
                                 max_abs_df_over_f0=float((np.abs(df)/f0s).max()),
                                 entering_mean=float(ent.mean()), entering_max=int(ent.max()),
                                 lost_mean=float(lost.mean()), lost_max=int(lost.max()),
                                 gained_mean=float(gained.mean()),
                                 lost_per_entering_max=float(ratio.max()), lost_per_entering_mean=float(ratio.mean()),
                                 corr_f0=float(np.corrcoef(f0s, np.array([x['d'][k]['f0'] for x in out['rows']]))[0,1]))
    S1 = np.array([x['S1'] for x in out['rows']]); K1 = np.array([x['K1'] for x in out['rows']])
    summ['S1'] = dict(mean=float(S1.mean()), rms=float(np.sqrt((S1**2).mean())), max=float(S1.max()), over_sqrtN_rms=float(np.sqrt((S1**2).mean())/math.sqrt(len(us))), over_sqrtN_max=float(S1.max()/math.sqrt(len(us))))
    summ['K1'] = dict(mean=float(K1.mean()), rms=float(np.sqrt((K1**2).mean())), max=float(K1.max()), over_sqrtN_rms=float(np.sqrt((K1**2).mean())/math.sqrt(len(us))), over_sqrtN_max=float(K1.max()/math.sqrt(len(us))))
    summ['seconds'] = round(time.time()-t0)
    print(json.dumps(summ, indent=1))
    json.dump(out, open(f'osc_{R}.json', 'w'))
    json.dump(summ, open(f'osc_{R}_summary.json', 'w'), indent=1)

main()
