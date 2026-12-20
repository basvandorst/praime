import math
from cum import load_obs, summary
from fam import irr, st_means, lp_bin, lp_binpoi
stm = st_means()
obsd = {}
for line in open('obs_deficits.txt'):
    t = line.split('|')
    D = int(t[0].split()[0])
    for i, part in enumerate(t):
        w = part.split()
        jj = [x for x in w if x.startswith('j')]
        obsd[(D, int(jj[0][1:]))] = float(w[-1])
for D in (15, 16, 17):
    _, res = summary(load_obs(f'te_{D}.txt'))
    W = 2 ** D - 1 - sum(irr(d) for d in range(1, D))
    for j in range(3, 7):
        k = D + j
        E, mu1, v1, t1, muc, vc, tc, wl, wk2, wk3 = res[k]
        rho = wk2 / wl
        eps = (wk3 - wl * rho * (2 * rho - 1)) / wl
        lam = math.log(stm[D][k] / W) / (math.log(rho) / (1 - rho))
        k3 = lam * rho * (2 * rho - 1) + eps * lam
        f2 = 1 - math.exp(lp_binpoi(lam, rho, k3) - lp_bin(lam, rho))
        print(f"D={D} j={j} observed-eps F2 deficit {f2:.4f} obs {obsd[(D,j)]:.4f} closure {f2/obsd[(D,j)]:.3f}")
