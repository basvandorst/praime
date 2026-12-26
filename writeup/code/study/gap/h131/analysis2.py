# gapH131: the mean-field response sum R = sum_v (f_v - kappa_v m_v)(phi_v) against V on the three data sets; split by n; joint fit.
import sys, math, json, numpy as np
from common import *
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
out = {}
for tag, npz, cons in (("rand_1e8", "kernel_100000000_131.npz", None), ("rand_1e9", "kernel_1000000000_1319.npz", None), ("cons_1e8", "kernel_100000000_131.npz", (100012345, 2048))):
    d = np.load(npz); Y0 = int(round(d["Ys"][0], -int(math.log10(d["Ys"][0])) + 1)) if False else int(10 ** round(math.log10(d["Ys"][0])))
    Q = d["Q"]; Pp = d["Pp"]; Nn = d["Nn"]; S = d["S"]; lam0 = d["lam0"]; F = d["F"]; M = d["M"]; xv = d["xv"]
    ellbar = d["ellbar"]
    lb = np.linspace(math.log(Y0 ** BETA), math.log(Y0 ** 0.5), 13)


    kap = Q / np.interp(np.log(xv), 0.5 * (lb[1:] + lb[:-1]), ellbar)
    kconst = np.full(len(Q), float(kap[lam0 < 8].mean()))
    if cons is None:
        Ys = d["Ys"]; V = d["V"]
    else:
        Ys = np.arange(cons[0], cons[0] + cons[1]); V = np.array([len(hull_edges(int(Y))[0]) for Y in Ys], float)
    NY = len(Ys)
    groups = {"n<100": Nn < 100, "100<=n<300": (Nn >= 100) & (Nn < 300), "300<=n<1000": (Nn >= 300) & (Nn < 1000), "n>=1000": Nn >= 1000}
    Pt = np.zeros(NY); Mk = np.zeros(NY); Mc = np.zeros(NY); Rg = {g: np.zeros(NY) for g in groups}; Pg = {g: np.zeros(NY) for g in groups}
    for it, Y in enumerate(Ys):
        phi, lam = phases(int(Y), Nn)
        fv = interp_rows(F, phi); mv = interp_rows(M, phi)
        Pt[it] = fv.sum(); Mk[it] = (kap * mv).sum(); Mc[it] = (kconst * mv).sum()
        for g, sel in groups.items():
            Rg[g][it] = (fv[sel] - kap[sel] * mv[sel]).sum(); Pg[g][it] = fv[sel].sum()
    R = Pt - Mk; Rc = Pt - Mc; dV = V - V.mean()
    X = np.stack([Pt - Pt.mean(), Mk - Mk.mean()], 1); ab = np.linalg.lstsq(X, dV, rcond=None)[0]
    res = dV - X @ ab
    row = dict(NY=NY, sdV=float(V.std(ddof=1)), sdP=float(Pt.std(ddof=1)), sdMk=float(Mk.std(ddof=1)), sdR=float(R.std(ddof=1)),
               corr_V_P=corr(dV, Pt), corr_V_Mk=corr(dV, Mk), corr_V_R=corr(dV, R), corr_V_Rconst=corr(dV, Rc), corr_P_Mk=corr(Pt, Mk),
               fit_a=float(ab[0]), fit_b=float(ab[1]), fit_R2=float(1 - res.var() / dV.var()), kappa_mean=float(kconst[0]),
               slope_V_on_R=float(np.polyfit(R, V, 1)[0]),
               groups={g: dict(ndir=int(sel.sum()), sdR=float(Rg[g].std(ddof=1)), sdP=float(Pg[g].std(ddof=1)), corr_V=corr(dV, Rg[g]), corr_V_P=corr(dV, Pg[g])) for g, sel in groups.items()})
    out[tag] = row
    print(f"{tag}: NY={NY} sd V {row['sdV']:.2f} | sd P~ {row['sdP']:.2f} sd M_kappa {row['sdMk']:.2f} sd R {row['sdR']:.2f} | corr(V,P~) {row['corr_V_P']:+.3f} corr(V,M_kappa) {row['corr_V_Mk']:+.3f} corr(V,R) {row['corr_V_R']:+.3f} (const kappa {row['corr_V_Rconst']:+.3f}) | fit V ~ a P~ + b M_kappa: a {ab[0]:+.2f} b {ab[1]:+.2f} R2 {row['fit_R2']:.3f}; slope of V on R {row['slope_V_on_R']:.2f}; kappa {kconst[0]:.3f}")
    for g in groups: print(f"    {g:12s} ndir {row['groups'][g]['ndir']:5d}  sd R_g {row['groups'][g]['sdR']:5.2f} sd P_g {row['groups'][g]['sdP']:5.2f}  corr(V, R_g) {row['groups'][g]['corr_V']:+.3f}  corr(V, P_g) {row['groups'][g]['corr_V_P']:+.3f}")
    if cons is not None:
        n = NY; w = np.hanning(n); fr = np.fft.rfftfreq(n); per = 1 / np.maximum(fr, 1e-12); low = (per > 1000) & (fr > 0)
        def spec(a): return np.abs(np.fft.rfft((a - a.mean()) * w)) ** 2
        SV = spec(V); SR = spec(R)
        # low-pass both (periods > 1000) and correlate
        def lowpass(a):
            A = np.fft.rfft(a - a.mean()); A[~low] = 0; return np.fft.irfft(A, n)
        Vl = lowpass(V); Rl = lowpass(R); Rl100 = lowpass(Rg["n<100"]); Rl300 = lowpass(Rg["100<=n<300"])
        print(f"    low-pass (period > 1000): corr(V_low, R_low) {corr(Vl, Rl):+.3f}; corr(V_low, R_low[n<100]) {corr(Vl, Rl100):+.3f}; corr(V_low, R_low[100<=n<300]) {corr(Vl, Rl300):+.3f}; var share of V_low explained by R_low: {1 - np.var(Vl - np.polyfit(Rl, Vl, 1)[0] * Rl) / np.var(Vl):.3f}")
        hi = ~low & (fr > 0)
        def highpass(a):
            A = np.fft.rfft(a - a.mean()); A[~hi] = 0; return np.fft.irfft(A, n)
        print(f"    high-pass (period <= 1000): corr(V_hi, R_hi) {corr(highpass(V), highpass(R)):+.3f}")
        out[tag]["lowpass"] = dict(corr_V_R=corr(Vl, Rl), corr_V_R100=corr(Vl, Rl100), corr_V_R300=corr(Vl, Rl300), corr_hi=corr(highpass(V), highpass(R)))
json.dump(out, open("analysis2.json", "w"), indent=1)
