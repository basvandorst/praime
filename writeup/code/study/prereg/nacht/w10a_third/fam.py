import math, sys
from cum import load_obs, summary

def irr(n):
    def mob(k):
        r, p = 1, 2
        while p * p <= k:
            if k % p == 0:
                k //= p
                if k % p == 0: return 0
                r = -r
            p += 1
        return -r if k > 1 else r
    return sum(mob(d) * 2 ** (n // d) for d in range(1, n + 1) if n % d == 0) // n

def st_means(path='st_means.txt'):
    out = {}
    for line in open(path):
        t = line.split()
        D = int(t[0])
        out[D] = {int(a.split(':')[0]): float(a.split(':')[1]) for a in t[2:]}
    return out

def lp_bin(lam, rho):
    return lam / (1 - rho) * math.log(rho)

def lp_binpoi(lam, rho, k3):
    s2 = rho * lam
    rb = (s2 - k3) / (lam - s2) / 2
    if rb >= rho or rb <= 0: return None
    p = 1 - rb
    A = (lam - s2) / p
    nu = lam - A
    return A / p * math.log(rb) - nu

def ratios(lam, rho, eps):
    k3 = lam * rho * (2 * rho - 1) + eps * lam
    f1 = -eps * lam / 6
    b = lp_binpoi(lam, rho, k3)
    f2 = b - lp_bin(lam, rho) if b is not None else float('nan')
    return f1, f2

if __name__ == '__main__':
    stm = st_means()
    for D in (12, 13, 14):
        rows = load_obs(f'tr_{D}.txt')
        _, res = summary(rows)
        W = 2 ** D - 1 - sum(irr(d) for d in range(1, D))
        for j in range(3, 7):
            k = D + j
            E, mu1, v1, t1, muc, vc, tc, wl, wk2, wk3 = res[k]
            rho = wk2 / wl
            eps = (wk3 - wl * rho * (2 * rho - 1)) / wl
            est = stm[D][k]
            lam_eff = math.log(est / W) / (math.log(rho) / (1 - rho))
            f1, f2 = ratios(lam_eff, rho, eps)
            obs_d = 1 - E / est
            print(f"D={D} j={j} E_obs {E:.2f} ST {est:.2f} deficit {obs_d:.4f} | lam_eff {lam_eff:.3f} (mean {wl:.3f}) rho {rho:.4f} eps {eps:.4f} | F1 {1-math.exp(f1):.4f} F2 {1-math.exp(f2):.4f} | needed c=ln/(eps*lam_eff) {-math.log(1-obs_d)/(eps*lam_eff):.3f}")
