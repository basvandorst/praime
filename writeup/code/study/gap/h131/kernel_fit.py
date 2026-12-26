# gapH131: fit the response kernel beta_L(phi) and compare its shape with the candidates. usage: kernel_fit.py kernel_Y0_seed.npz
import sys, math, json, numpy as np
d = np.load(sys.argv[1]); Y0 = int(d["Ys"][0] // 10 ** int(math.log10(d["Ys"][0])) * 10 ** int(math.log10(d["Ys"][0])))
V = d["V"]; N = d["N"]; Pt = d["Pt"]; Mt = d["Mt"]; Q = d["Q"]; Pp = d["Pp"]; lam0 = d["lam0"]; F = d["F"]; M = d["M"]; xv = d["xv"]
bands = d["bands"]; NY, NB, NBIN = N.shape
BETA = 0.41
# local mean edge x-length <ell>(x), 12 log-x bins
lb = np.linspace(math.log(Y0 ** BETA), math.log(Y0 ** 0.5), 13)
# edge arrays replaced by the stored ellbar (file size)
ellbar = d["ellbar"]
kap = Q / np.interp(np.log(xv), 0.5 * (lb[1:] + lb[:-1]), ellbar)
band = np.digitize(lam0, bands) - 1
dV = V - V.mean()
# regression of dV on the bin counts (all bands jointly), centred
X = N.reshape(NY, NB * NBIN); Xc = X - X.mean(0)
beta, *_ = np.linalg.lstsq(Xc, dV, rcond=None)
res = dV - Xc @ beta; R2 = 1 - res.var() / dV.var()
sigma2 = res.var() * NY / (NY - NB * NBIN - 1)
cov = sigma2 * np.linalg.pinv(Xc.T @ Xc); se = np.sqrt(np.diag(cov))
beta = beta.reshape(NB, NBIN); se = se.reshape(NB, NBIN)
phis = (np.arange(NBIN) + 0.5) / NBIN
def corr(a, b):
    a = a - a.mean(); b = b - b.mean(); den = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / den) if den > 0 else float('nan')
def fund_phase(a):
    """phase (cycles) of the fundamental Fourier mode of a periodic profile sampled at bin centres"""
    c = np.sum(a * np.exp(-2j * math.pi * phis)); return float(np.angle(c) / (2 * math.pi)), float(abs(c) * 2 / len(a))
out = dict(Y0=Y0, NY=NY, R2=float(R2), ellbar=ellbar.tolist(), kappa_mean_lam_lt_8=float(kap[lam0 < 8].mean()), bands=[])
print(f"Y0={Y0} NY={NY}: regression R^2 = {R2:.3f}; <ell>(x) = {np.round(ellbar,1).tolist()}; mean kappa (lambda<8) = {kap[lam0<8].mean():.3f}")
print("band        | ndir | corr(beta,f) corr(beta,f') corr(beta,r=f-kappa m) corr(beta, f(phi+1/4)) | lag of beta behind f (cycles) | amp beta / amp f | beta rms / se")
for L in range(NB):
    sel = band == L
    if sel.sum() == 0: continue
    # candidate profiles averaged over the band's directions, on the NBIN grid (F, M are on NPHI = 50 grid: average down)
    def tobins(T):
        t = T[sel].mean(0); g = (np.arange(T.shape[1]) + 0.5) / T.shape[1]
        return np.array([t[(g >= k / NBIN) & (g < (k + 1) / NBIN)].mean() for k in range(NBIN)])
    f = tobins(F); m_k = tobins(M * kap[:, None]) if False else None
    mk = np.array([ (M[sel] * kap[sel][:, None]).mean(0)[(np.arange(50)+0.5)/50 >= k/NBIN].tolist()[0] for k in range(NBIN)]) if False else None
    # proper: kappa-weighted m averaged over directions, then binned
    tm = (M[sel] * kap[sel][:, None]).mean(0); g = (np.arange(50) + 0.5) / 50
    km = np.array([tm[(g >= k / NBIN) & (g < (k + 1) / NBIN)].mean() for k in range(NBIN)])
    r = f - km
    fp = np.gradient(f, 1.0 / NBIN); fq = np.roll(f, -NBIN // 4)   # f(phi + 1/4)
    b = beta[L]
    ph_b, amp_b = fund_phase(b); ph_f, amp_f = fund_phase(f)
    lag = (ph_b - ph_f) % 1.0          # beta's fundamental is f's fundamental shifted by +lag in phi: since phi decreases in Y, a shift +lag in phi is a lag in Y
    row = dict(band=f"[{bands[L]},{bands[L+1]})", ndir=int(sel.sum()), corr_f=corr(b, f), corr_fprime=corr(b, fp), corr_r=corr(b, r), corr_fshift=corr(b, fq),
               lag_cycles=lag, amp_ratio=float(amp_b / amp_f) if amp_f > 0 else None, snr=float(np.sqrt(np.mean(b ** 2)) / np.mean(se[L])),
               beta=b.tolist(), se=se[L].tolist(), f=f.tolist(), r=r.tolist(), fprime=fp.tolist())
    out["bands"].append(row)
    print(f"{row['band']:11s} | {row['ndir']:4d} | {row['corr_f']:+.2f}        {row['corr_fprime']:+.2f}         {row['corr_r']:+.2f}                  {row['corr_fshift']:+.2f}            | {lag:.2f}                      | {row['amp_ratio']:.2f}            | {row['snr']:.1f}")
# sums
Rsum = Pt - (Mt * 0)  # placeholder; recompute R with kappa per direction requires phi per Y, done in taskc; here use Pt and Mt
print(f"corr(dV, Ptilde) = {corr(dV, Pt):+.3f};  corr(dV, Mt=sum q m) = {corr(dV, Mt):+.3f};  corr(Ptilde, Mt) = {corr(Pt, Mt):+.3f}")
out["corr_V_Pt"] = corr(dV, Pt); out["corr_V_Mt"] = corr(dV, Mt)
json.dump(out, open(sys.argv[1].replace(".npz", "_fit.json"), "w"), indent=1)
