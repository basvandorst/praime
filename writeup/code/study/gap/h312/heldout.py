import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx, narrow_set
from od import cd_profile
from scan import clo_profile, isprime
from mech import mech

SEED = 20261227
Y = 3 * 10**12 + (SEED * 7919 % 10**6) * 1000003
M = 2000
x0 = math.isqrt(Y)
print("held-out Y =", Y, " x0 =", x0, " c = Y-x0^2 =", Y - x0*x0,
      " c/x0 =", (Y - x0*x0)/x0, " perfect square:", x0*x0 == Y, flush=True)
d = perx(Y)
xs, u, pid, kk = narrow_set(d)
N = len(xs); P = int(d['narrow'].sum()); ell = N/P; W = int(d['W'])
dmax = int(2.5*ell)
print(f"N={N} P={P} l={ell:.2f} W={W} dmax={dmax}", flush=True)
c, _ = cd_profile(xs, u, M, dmax)
ds = int(np.argmax(c[1:]) + 1)
cl, _ = clo_profile(xs, u, M, dmax)
dc = int(np.argmax(cl[1:]) + 1)
lo_, hi_ = max(1, round(0.5*ds)), round(1.5*ds)
win = range(lo_, hi_+1)
pr = [c[i] for i in win if isprime(i)]; co = [c[i] for i in win if not isprime(i)]
gmin = Y / (2.0*math.isqrt(Y))**3
out = dict(Y=Y, c_mod=Y-x0*x0, c_over_x0=(Y-x0*x0)/x0, N=N, P=P, ell=ell, W=W, M=M,
    dstar=ds, OD_from_cd=float(c.sum()), clo_argmax=dc, gap=abs(dc-ds),
    spike=float(cl[dc]/(2.0/M)), rho_p=float(np.mean(pr)/np.mean(co)),
    d_over_W=ds/W, d_over_ell=ds/ell, d_over_Y16=ds/Y**(1/6),
    d_over_gmin13=ds/gmin**(-1/3),
    top8=[int(i) for i in np.argsort(-c[1:])[:8] + 1])
print(json.dumps(out, indent=1), flush=True)
mm = mech(Y, ds, M)
out['mech'] = mm
print("mech: |Y d/(x(x+d))| close median %.6f vs all %.6f; mean k close %.2f vs all %.2f; k|d* %.3f"
      % (mm['med_absD_close'], mm['med_absD_all'], mm['mean_k_close'], mm['mean_k_all'],
         mm['k_divides_d']))
json.dump({**out, 'c': c.tolist(), 'clo': cl.tolist()}, open('heldout.json','w'))
