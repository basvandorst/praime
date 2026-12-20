import math
from cum import load_obs, summary
from fam import irr, st_means, lp_bin, lp_binpoi

C4 = 0.722
stm = st_means()
tr = {D: summary(load_obs(f'tr_{D}.txt'))[1] for D in (12, 13, 14)}

def eps_of(res, k):
    E, mu1, v1, t1, muc, vc, tc, wl, wk2, wk3 = res[k]
    rho = wk2 / wl
    return (wk3 - wl * rho * (2 * rho - 1)) / wl, rho, wl

def corr(lam, rho, eps):
    k3 = lam * rho * (2 * rho - 1) + eps * lam
    b = lp_binpoi(lam, rho, k3)
    return 1 - math.exp(b - lp_bin(lam, rho)), 1 - math.exp(-C4 * eps * lam)

for j in range(3, 7):
    e12, r12, _ = eps_of(tr[12], 12 + j)
    e13, r13, l13 = eps_of(tr[13], 13 + j)
    e14, r14, l14 = eps_of(tr[14], 14 + j)
    q_mid = e14 / e13
    q_lo = e13 / e12
    for D in (15, 16, 17):
        s = D - 14
        rho = r14 + (r14 - r13) * s
        k = D + j
        W = 2 ** D - 1 - sum(irr(d) for d in range(1, D))
        est = stm[D][k]
        lam = math.log(est / W) / (math.log(rho) / (1 - rho))
        out = []
        for name, eps in (('lo', e14 * q_lo ** s), ('mid', e14 * q_mid ** s), ('hi', e14)):
            f2, f4 = corr(lam, rho, eps)
            out.append((name, eps, f2, f4))
        lam_mean = l14 + (l14 - l13) * s
        k3w = lam_mean * rho * (2 * rho - 1) + out[1][1] * lam_mean
        print(f"D={D} j={j} n={k} ST {est:.3f} rho_within {rho:.4f} lam_eff {lam:.3f} lam_mean~{lam_mean:.3f} k3_within_pred {k3w:.4f} | " +
              ' '.join(f"{nm}: eps {e:.4f} dF2 {a:.4f} dF4 {b:.4f}" for nm, e, a, b in out) +
              f" | E_F2 {est*(1-out[1][2]):.3f} E_F4 {est*(1-out[1][3]):.3f}")
