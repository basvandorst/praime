# gapH136 items 2-5: own reproduction of the response law with LAW-based <ell>(x) (no circularity), fresh random Y, displacement test,
# quadrature phases of the profiles, long-period share on 1024 consecutive Y.
import sys, math, time, json, numpy as np
from common import *
Y0 = 10 ** 8; CP = 0.692543094
rng = np.random.default_rng(136)
Q, Pp, Nn, S, n_max = directions(Y0)
phi0, lam0 = phases(Y0, Nn)
t0 = time.time(); F, M = profile_tables(lam0, S, Nn); print("tables", round(time.time() - t0, 1), "s, D =", len(Q), flush=True)
xv = np.sqrt(Y0 * Q / Pp)
# law-based mean edge length: density c' Y^(1/3)/x per unit x  =>  <ell>(x) = x / (c' Y^(1/3))
ell_law = lambda x: x / (CP * Y0 ** (1 / 3))
kap_law = Q / ell_law(xv)
kap_lam = CP * (lam0 / 2) ** (1 / 3)        # closed form: kappa = c' (lambda/2)^(1/3)
print("kappa closed form vs law-x: max rel diff", float(np.max(np.abs(kap_law - kap_lam) / kap_lam)), "; mean kappa (lambda<8):", float(kap_law[lam0 < 8].mean()))
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
def sums(Y, kap):
    phi, lam = phases(int(Y), Nn); fv = interp_rows(F, phi); mv = interp_rows(M, phi)
    return fv.sum(), (kap * mv).sum()
# ---- (2c) 300 fresh random Y at 1e8
HY = int(200 * math.sqrt(Y0)); Ys = np.sort(Y0 + rng.integers(0, HY, 300))
V = np.zeros(300); Pt = np.zeros(300); Mk = np.zeros(300); EX = []; EL = []
for it, Y in enumerate(Ys):
    hull, edges = hull_edges(int(Y)); V[it] = len(hull)
    for (q, p, k, xm) in edges: EX.append(xm); EL.append(q * (k - 1))
    Pt[it], Mk[it] = sums(Y, kap_law)
R = Pt - Mk; dV = V - V.mean()
X = np.stack([Pt - Pt.mean(), Mk - Mk.mean()], 1); ab = np.linalg.lstsq(X, dV, rcond=None)[0]; R2 = 1 - np.var(dV - X @ ab) / np.var(dV)
print(f"fresh 300 Y at 1e8, LAW kappa: sd V {V.std(ddof=1):.2f} sd P {Pt.std(ddof=1):.2f} sd R {R.std(ddof=1):.2f} | corr(V,P) {corr(V,Pt):+.3f} corr(V,R) {corr(V,R):+.3f} corr(V,Mk) {corr(V,Mk):+.3f} | fit a {ab[0]:+.2f} b {ab[1]:+.2f} R2 {R2:.3f} | slope V on R {np.polyfit(R,V,1)[0]:.2f}")
# measured <ell>(x) from THESE hulls (as h131 did) for comparison
EX = np.array(EX); EL = np.array(EL, float); lb = np.linspace(math.log(Y0 ** BETA), math.log(Y0 ** 0.5), 13)
idx = np.clip(np.digitize(np.log(EX), lb) - 1, 0, 11); ellbar = np.array([EL[idx == k].mean() for k in range(12)])
xc = np.exp(0.5 * (lb[1:] + lb[:-1]))
print("measured <ell> by bin:", np.round(ellbar, 1).tolist()); print("law <ell> by bin:     ", np.round(ell_law(xc), 1).tolist())
kap_meas = Q / np.interp(np.log(xv), np.log(xc), ellbar)
Mk2 = np.array([sums(Y, kap_meas)[1] for Y in Ys]); R2v = Pt - Mk2
print(f"same Y, MEASURED kappa (circular, as h131): corr(V,R) {corr(V, R2v):+.3f}")
# (2d) centring check: R centred by its sample mean; V by its sample mean; both fine. Also corr of V with the constant-kappa R:
kc = np.full(len(Q), float(kap_law[lam0 < 8].mean())); Mk3 = np.array([sums(Y, kc)[1] for Y in Ys])
print(f"constant kappa: corr(V,R) {corr(V, Pt - Mk3):+.3f}")
# ---- (3) displacement test on exact hulls: for each edge (x-length L_e = q(k-1)), vertices in window of +-3 <ell>(x) around its midpoint
rows = []
for Y in Ys[:60]:
    hull, edges = hull_edges(int(Y)); xs = np.array([h[0] for h in hull])
    for (q, p, k, xm) in edges:
        Le = q * (k - 1); el = ell_law(xm); w = 3 * el
        cnt = int(((xs >= xm - w) & (xs <= xm + w)).sum())
        rows.append((Le / el, cnt - 2 * w / el, k))
rows = np.array(rows)
sl, ic = np.polyfit(rows[:, 0], rows[:, 1], 1)
print(f"displacement: {len(rows)} edges; regression of (count - expected 6) on L_e/<ell>: slope {sl:+.3f} intercept {ic:+.3f}")
for lo, hi in ((0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 100)):
    s = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
    if s.sum(): print(f"   L_e/<ell> in [{lo},{hi}): n {s.sum():5d} mean L/<ell> {rows[s,0].mean():.2f} mean deficit {rows[s,1].mean():+.2f}")
# ---- (4) quadrature: fundamental phases of f and r for three lambdas (s-average over 16 s values)
phis = (np.arange(NPHI) + 0.5) / NPHI
def fund(a):
    c = np.sum(a * np.exp(-2j * math.pi * phis)); return float(np.angle(c) / (2 * math.pi)), float(2 * abs(c) / len(a))
print("lambda | kappa | corr(m,f) | max(m-f) | phase f | phase r | lag (cycles, r behind f in phi) | amp r / amp f")
for lam in (0.7, 1.5, 3.0, 6.0):
    kap = CP * (lam / 2) ** (1 / 3); n = int(round((lam * math.sqrt(Y0) / 2) ** (2 / 3)))
    fs = []; ms = []
    for s in (np.arange(16) + 0.5) / 16:
        f, m = profiles(lam, float(s), n); fs.append(f); ms.append(m)
    f = np.mean(fs, 0); m = np.mean(ms, 0); r = f - kap * m
    pf, af = fund(f); pr, ar = fund(r)
    print(f"{lam:5.1f} | {kap:.3f} | {corr(m,f):+.3f} | {float((m-f).max()):.3f} | {pf:+.3f} | {pr:+.3f} | {(pr-pf)%1:.3f} | {ar/af if af>1e-9 else float('nan'):.3f}")
# ---- (5) long-period share: 1024 consecutive Y at 1e8 (fresh start), own low-pass (period > 1000)
YS = 100031337; CNT = 1024
Vc = np.zeros(CNT); Rc = np.zeros(CNT); Pc = np.zeros(CNT)
for it, Y in enumerate(range(YS, YS + CNT)):
    Vc[it] = len(hull_edges(Y)[0]); a, b = sums(Y, kap_law); Pc[it] = a; Rc[it] = a - b
n = CNT; fr = np.fft.rfftfreq(n); low = (fr > 0) & (fr < 1 / 1000)
def lp(a):
    A = np.fft.rfft(a - a.mean()); A[~low] = 0; return np.fft.irfft(A, n)
Vl, Rl, Pl = lp(Vc), lp(Rc), lp(Pc)
share = 1 - np.var(Vl - np.polyfit(Rl, Vl, 1)[0] * Rl) / np.var(Vl)
w = np.hanning(n); SV = np.abs(np.fft.rfft((Vc - Vc.mean()) * w)) ** 2
print(f"consecutive {CNT} Y from {YS}: corr(V,R) {corr(Vc,Rc):+.3f} corr(V,P) {corr(Vc,Pc):+.3f}; V power share above period 1000: {SV[low].sum()/SV[1:].sum():.3f}; corr(V_low,R_low) {corr(Vl,Rl):+.3f}; low-frequency variance of V explained by R_low: {share:.3f}; corr(V_low,P_low) {corr(Vl,Pl):+.3f}")
json.dump(dict(Ys=Ys.tolist(), V=V.tolist(), Pt=Pt.tolist(), R=R.tolist(), ellbar=ellbar.tolist(), Vc=Vc.tolist(), Rc=Rc.tolist()), open("resp.json", "w"))
print("done", round(time.time() - t0, 1), "s")
