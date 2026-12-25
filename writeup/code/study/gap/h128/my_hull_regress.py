# gapH128 referee: independent vertex count (right-to-left scan, integer cross products) and regression of Mix on P_pure
# for the fresh run hm_fresh_100000000.json (seed 12821).
import json, math, sys, numpy as np
d = json.load(open(sys.argv[1])); rows = d['rows']; BETA = 0.41
def V_rl(Y):
    z = int(math.floor(Y**BETA)); A = math.isqrt(Y)
    pts = [(x, Y//x + 1) for x in range(A, z, -1)]  # right to left
    H = []
    for (x, y) in pts:
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            # lower hull scanning leftwards: pop if H[-1] is on or above segment H[-2]->p
            if (x2 - x1)*(y - y1) - (y2 - y1)*(x - x1) >= 0: H.pop()
            else: break
        H.append((x, y))
    return len(H)
V = np.array([r['V'] for r in rows], float); Vm = np.array([V_rl(r['Y']) for r in rows], float)
P = np.array([r['P_pure'] for r in rows]); M = np.array([r['Mix'] for r in rows]); dev = V - rows[0]['sumPv']
Ps = np.array([r['P_smooth'] for r in rows])
mism = int((V != Vm).sum())
def slope(a, b):
    A = np.vstack([a, np.ones_like(a)]).T; coef, res, *_ = np.linalg.lstsq(A, b, rcond=None)
    resid = b - A @ coef; se = math.sqrt(resid.var(ddof=2) / ((a - a.mean())**2).sum()); return coef[0], se
s, se = slope(P, M); s2, se2 = slope(Ps, M)
c = lambda a, b: float(np.corrcoef(a, b)[0, 1])
res = dict(n=len(rows), V_mismatches=mism, corr_P_dev=c(P, dev), corr_Psmooth_dev=c(Ps, dev), corr_P_Mix=c(P, M),
           slope_Mix_on_P=s, se=se, slope_Mix_on_Psmooth=s2, se2=se2,
           var_V=float(V.var(ddof=1)), var_P=float(P.var(ddof=1)), var_Mix=float(M.var(ddof=1)), cov2=float(2*np.cov(P, M)[0, 1]),
           var_sum_check=float(np.var(P + M, ddof=1)), var_Vmodel=float(np.var([r['V_model'] for r in rows], ddof=1)))
print(json.dumps(res, indent=1)); json.dump(res, open('my_regress.json', 'w'), indent=1)
