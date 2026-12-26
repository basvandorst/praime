# Decompose Var(a) into the slope part (a follows t_k* with slope |k*|) and the jump part, and record |k*|.
import numpy as np, json, sys
exec(open('lemmaI_var.py').read().split('t0 = time.time()')[0])
M = 20000; bgrid = np.linspace(0, 1, M, endpoint=False)
a = np.concatenate([a_of_beta(bgrid[i:i+500]) for i in range(0, M, 500)])
d = np.diff(np.concatenate([a, a[:1]]))
thr = 3.0 * W / M            # a continuous piece moves at most W/M per grid step
jumps = np.abs(d) > thr
res = dict(R=R, W=W, M=M, var_total=float(np.abs(d).sum()), slope_part=float(np.abs(d[~jumps]).sum()),
           jump_part=float(np.abs(d[jumps]).sum()), n_jumps=int(jumps.sum()),
           mean_abs_slope=float(np.abs(d[~jumps]).mean() * M), rho=0.692543 * gamma ** (1/3))
res['slope_part_times_rho'] = res['slope_part'] * res['rho']; res['jump_part_times_rho'] = res['jump_part'] * res['rho']
print(json.dumps(res)); json.dump(res, open(f'decomp_R{int(R)}.json', 'w'))
