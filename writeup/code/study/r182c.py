"""Round 182, the asymptote check (round 57's method for the loops): the entropy of the order-2 conditioned gap law on the
loop's grid at lambda beyond the data, against log2(e lambda) - K_q / ln 2. G = 16 phi(q) lambda as in round 57.
usage: R182_Q=3 python3 r182c.py 30,50,70,100   (appends to r182c.json)"""
import os, sys, json, math, time
import numpy as np
import r182b

OUT = r182b.OUT; PATH = os.path.join(OUT, 'r182c.json')
Q = r182b.Q; PHI = r182b.PHI; STEP = r182b.STEP
K = 0.7627474
K_Q = K + sum((p - 2) / (p - 1) * math.log((p - 1) / (p - 2)) for p in (3, 5, 7) if Q % p == 0)

if __name__ == '__main__':
    res = json.load(open(PATH)) if os.path.exists(PATH) else {}
    for lam in map(float, sys.argv[1].split(',')):
        key = 'q%d_lam%g' % (Q, lam)
        if key in res:
            continue
        t0 = time.time(); import r47
        rho0 = 1 / (lam * r47.RHO_DEN); G = int(16 * PHI * lam) // STEP * STEP
        Ds = np.arange(STEP, G + 1, STEP); w = np.array([r182b.law_weight(int(h), rho0) for h in Ds])
        mass = w.sum(); p = w / mass; H = float(-np.sum(p * np.log2(p))); asym = math.log2(math.e * lam) - K_Q / math.log(2)
        res[key] = {'q': Q, 'lambda': lam, 'H_law': H, 'H_asym': asym, 'diff': H - asym, 'lambda_times_diff': lam * (H - asym),
                    'mass': float(mass), 'mean_gap_over_phi_lambda': float(np.sum(p * Ds)) / (PHI * lam), 'G': int(G), 'secs': round(time.time() - t0)}
        json.dump(res, open(PATH, 'w'), indent=1)
        print(key, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in res[key].items()}, flush=True)
