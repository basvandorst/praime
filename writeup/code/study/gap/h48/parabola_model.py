"""Local model: lattice Z^2 = Z v + Z u (det 1) near the tangent point of v; curve = parabola.
In (a, m) lattice coordinates a point is inside iff |a + m s + theta0| <= W_m/2, W_m = 2 sqrt(2 (m+phi)/lambda), m = 0,1,2,...
(m = line index below the tangent, phi, theta0 uniform in [0,1), s uniform in (-1/2, 1/2]).
Upper hull of the inside points; E_w = 1 iff direction w = (da, dm) is an upper-hull edge (with both endpoints at m <= MTOP).
Outputs per lambda: P_v (direction (1,0)), Var, Cov(E_v, E_{(1,1)}), Cov(E_v, E_{(1,-1)}), corr, Cov(E_v, N_other) where
N_other = number of other upper-hull edges with small direction; then the variance factor
F = int lam^(-1/3) [P(1-P) + Cov(E_v, N_other)] dlam / int lam^(-1/3) P(1-P) dlam."""
import sys, math, json, time
import numpy as np
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
MWIN, MTOP, DAMAX, DMMAX = 16, 6, 8, 6

def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def sample(lam):
    phi, th, s = rng.random(), rng.random(), rng.random() - 0.5
    pts = []
    for m in range(MWIN + 1):
        half = math.sqrt(2*(m+phi)/lam); c = -(m*s + th)
        lo = math.ceil(c - half); hi = math.floor(c + half)
        for a in range(lo, hi + 1): pts.append((a, -m))
    pts.sort()
    up = []
    for p in reversed(pts):   # upper hull in (a, -m): traverse right to left, keep left turns... use standard
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0: up.pop()
        up.append(p)
    # up runs from rightmost to leftmost along the upper chain
    Ev = 0; Epp = 0; Epm = 0; Nother = 0
    for i in range(len(up) - 1):
        (a1, n1), (a2, n2) = up[i], up[i+1]
        m1, m2 = -n1, -n2
        if m1 > MTOP or m2 > MTOP: continue
        da, dm = a1 - a2, m1 - m2    # direction from left vertex to right vertex
        if dm < 0: da, dm = -da, -dm
        if dm == 0:
            Ev = 1
        else:
            if abs(da) <= DAMAX and dm <= DMMAX:
                Nother += 1
                if dm == 1 and da == 1: Epp = 1
                if dm == 1 and da == -1: Epm = 1
    return Ev, Epp, Epm, Nother

lams = np.exp(np.linspace(math.log(0.25), math.log(48), 19))
rows = []; t0 = time.time()
for lam in lams:
    X = np.array([sample(lam) for _ in range(NS)], float)
    Ev, Epp, Epm, No = X.T
    P = Ev.mean(); V = Ev.var()
    cpp = np.cov(Ev, Epp)[0,1]; cpm = np.cov(Ev, Epm)[0,1]; cno = np.cov(Ev, No)[0,1]
    rpp = cpp/math.sqrt(V*Epp.var()) if V*Epp.var() > 0 else float('nan')
    rows.append(dict(lam=lam, P=P, V=V, Ppp=Epp.mean(), cov_pp=cpp, cov_pm=cpm, corr_pp=rpp, cov_Nother=cno, Nother_mean=No.mean()))
    print(f"lam={lam:7.3f} P={P:.4f} (1-lam/4={max(0,1-lam/4):.3f}) V={V:.4f} P(1,1)={Epp.mean():.4f} cov(1,1)={cpp:+.4f} corr={rpp:+.3f} cov(1,-1)={cpm:+.4f} cov(E,Nother)={cno:+.4f} Nother={No.mean():.2f} t={time.time()-t0:.0f}s", flush=True)
# factor by trapezoid in log lambda, weight lam^(2/3) dt
t = np.log(lams); w = np.gradient(t)
num = sum(wi*l**(2/3)*(r['V'] + r['cov_Nother']) for wi, l, r in zip(w, lams, rows))
den = sum(wi*l**(2/3)*r['V'] for wi, l, r in zip(w, lams, rows))
print(f"variance factor F = {num/den:.4f}   (denominator ~ J = {den:.4f}; exact J on [0.25,48] ~ 0.93)")
json.dump(dict(NS=NS, rows=rows, F=num/den, den=den), open(f'parabola_model_{NS}.json', 'w'), indent=1)
