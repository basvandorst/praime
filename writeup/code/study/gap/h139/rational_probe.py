#!/usr/bin/env python3
# gapH139: targeted probe of the deciding offset at rational beta' = p/q (and tiny offsets) for q near gamma^(-1/3).
# For each q in [q0, q1] report: the number of p (coprime) with |k*| = q, the max |k*| over p, and q^3 gamma.
import numpy as np, json, sys, math
exec(open('kstar_scan.py').read().split('t0 = time.time()')[0])
q0, q1 = int(sys.argv[4]), int(sys.argv[5])
rows = []; overall = 0; arg = None
for q in range(q0, q1 + 1):
    bps = []
    for p in range(1, q):
        if math.gcd(p, q) == 1:
            for d in (0.0, 1e-7, -1e-7):
                bps.append((p / q + d) % 1.0)
    bps = np.array(bps)
    a, k = scan(bps)
    absk = np.abs(k)
    cnt_q = int((absk == q).sum()); mx = int(absk.max())
    if mx > overall: overall = mx; arg = (q, float(bps[int(absk.argmax())]), int(k[int(absk.argmax())]))
    rows.append(dict(q=q, q3gamma=q**3 * gamma, n_beta=len(bps), count_kstar_eq_q=cnt_q, max_abs_kstar=mx,
                     frac_a_eq_1_minus_q2gamma=float((np.abs((1 - a) - q**2 * gamma) < 1e-9).mean())))
    print(json.dumps(rows[-1]))
res = dict(R=R, gamma=gamma, g13=gamma**(-1/3), overall_max=overall, argmax=arg, rows=rows)
json.dump(res, open(f'rational_R{int(R)}_q{q0}_{q1}.json', 'w'))
print('MAX', overall, arg, 'C =', overall**3 * gamma)
