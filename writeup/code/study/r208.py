#!/usr/bin/env python3
"""Round 208: the heat flow on the Davenport-Heilbronn function and on L(s, chi) mod 5.

Registered in writeup/data/study/preregister/round208.txt.

Method (exact Fourier form, no L-function evaluation).  chi mod 5, chi(2) = i (odd), omega = exp(i arctan kappa).
  Xi_1(gamma) = omega^-1 (5/pi)^((s+1)/2) Gamma((s+1)/2) L(s, chi) at s = 1/2 + i gamma
              = int_R phi(v) e^{i gamma v} dv,   phi(v) = 2 omega^-1 theta_1(e^{2v}) e^{3v/2},
  theta_1(x) = sum_n n chi(n) exp(-pi n^2 x/5).
Heat flow (de Bruijn-Newman time t, the convention H_t(z) = int e^{t u^2} Phi(u) cos(zu) du, z = 2 gamma, u = v/2):
  Xi_1,t(gamma) = int phi(v) e^{t v^2/4} e^{i gamma v} dv  =  exp(-(t/4) d^2/dgamma^2) Xi_1.
Family: G_theta,t(gamma) = cos(theta) Xi_1,t(gamma) + sin(theta) Xi_1,t(-gamma); theta = 0: L(s, chi);
theta = pi/4: the Davenport-Heilbronn function (times sqrt 2 omega^-1 and the gamma factor).
The integral is a trapezoid sum with step HV on [-VMAX, VMAX] (aliases at gamma +- 2 pi/HV, relative size
< e^-50 for |gamma| <= 125; tail of phi below 1e-60), in 260-bit arithmetic (the sum cancels to e^{-pi gamma/4}).

Usage: r208.py prep <scratch>     t = 0 data only: zeros, off-line pairs, gaps, the registered predictions
       r208.py flow <scratch>     the registered flow; writes writeup/data/study/r208.json
       r208.py explore            NOT registered: the double-zero time of the pair near -85.1 ... -85.6 for theta = k pi/32
"""
import sys, os, json, time
import numpy as np
import mpmath as mp
import gmpy2

mp.mp.prec = 260
gmpy2.get_context().precision = 260
HV = mp.mpf(1)/50
VMAX = mp.mpf('2.8')
T = 120
H = 0.02
CHI = [0, 1, 1j, -1j, -1]
KAPPA = (mp.sqrt(10 - 2*mp.sqrt(5)) - 2)/(mp.sqrt(5) - 1)
OMEGA = mp.expj(mp.atan(KAPPA))

def theta1(x):
    s = mp.mpc(0); n = 1
    while True:
        e = mp.pi*n*n*x/5
        if e > 200: break
        if n % 5: s += n*mp.mpc(CHI[n % 5])*mp.exp(-e)
        n += 1
    return s

def build():
    nv = int(round(VMAX/HV))
    V = [HV*j for j in range(-nv, nv + 1)]
    C = [2*HV/OMEGA*theta1(mp.exp(2*v))*mp.exp(3*v/2) for v in V]
    return V, C
V, C = build()

def A(g, t=0, d=0):
    """Xi_1,t(g) (d = 0) or its d-th derivative in g; g may be complex."""
    g = mp.mpmathify(g); t = mp.mpf(t)
    s = mp.mpc(0)
    for v, c in zip(V, C):
        w = c*mp.exp(t*v*v/4 + 1j*g*v)
        if d: w *= (1j*v)**d
        s += w
    return s

def G(g, t=0, th=0, d=0):
    """G_theta,t(g) or its d-th derivative; real for real g."""
    if th == 0: r = A(g, t, d)
    else: r = mp.cos(th)*A(g, t, d) + (-1)**d*mp.sin(th)*A(-mp.mpmathify(g), t, d)
    return r.real if mp.im(g) == 0 else r

def to_g(x):
    return gmpy2.mpc(gmpy2.mpfr(mp.nstr(x.real, 80)), gmpy2.mpfr(mp.nstr(x.imag, 80)))

_GV = np.array([gmpy2.mpfr(mp.nstr(v, 80)) for v in V], dtype=object)
_GC = np.array([to_g(c) for c in C], dtype=object)

def sweep(t, T=T, h=H):
    """Re Xi_1,t on the grid -T, -T + h, ..., T: floats scaled by e^{pi |gamma|/4}, and the largest |Im|/|Re| scale."""
    n = int(round(T/h))
    tt = gmpy2.mpfr(str(t))
    w = np.array([c*gmpy2.exp(tt*v*v/4) for c, v in zip(_GC, _GV)], dtype=object)
    hh = gmpy2.mpfr(str(h))
    rot = np.array([gmpy2.exp(gmpy2.mpc(0, hh*v)) for v in _GV], dtype=object)
    ph = np.array([gmpy2.exp(gmpy2.mpc(0, -n*hh*v)) for v in _GV], dtype=object)
    out = np.empty(2*n + 1); imx = 0.0
    q = gmpy2.const_pi()/4
    for k in range(2*n + 1):
        s = (w*ph).sum()
        sc = gmpy2.exp(q*abs(k - n)*hh)
        out[k] = float(s.real*sc)
        imx = max(imx, abs(float(s.imag*sc)))
        ph = ph*rot
    return h*np.arange(-n, n + 1), out, imx

def family(vals, th):
    return np.cos(th)*vals + np.sin(th)*vals[::-1] if th else vals

def brackets(g, f):
    i = np.nonzero(np.sign(f[:-1])*np.sign(f[1:]) < 0)[0]
    return [(g[j], g[j+1]) for j in i]

def root(a, b, t, th, d=0):
    """Real zero of the d-th derivative of G in [a, b] (sign change assumed): Illinois."""
    fa, fb = G(a, t, th, d), G(b, t, th, d)
    a, b = mp.mpf(a), mp.mpf(b)
    assert fa*fb < 0, (a, b)
    for _ in range(60):
        c = (a*fb - b*fa)/(fb - fa); fc = G(c, t, th, d)
        if fc*fb < 0: a, fa = b, fb
        else: fa = fa/2
        b, fb = c, fc
        if abs(b - a) < mp.mpf(10)**-25: break
    return b

def real_zeros(t, th, T=T):
    g, v, imx = sweep(t, T)
    f = family(v, th)
    return [root(a, b, t, th) for a, b in brackets(g, f)], imx

def bad_extrema(g, f):
    """Grid indices of positive local minima / negative local maxima (a pair off the line nearby)."""
    k = np.arange(1, len(f) - 1)
    m = (np.abs(f[k]) < np.abs(f[k-1])) & (np.abs(f[k]) < np.abs(f[k+1])) & (f[k]*f[k-1] > 0) & (f[k]*f[k+1] > 0)
    return [float(g[j]) for j in k[m] if abs(g[j]) > 1]   # the scaling e^{pi|gamma|/4} has a cusp at 0

def extremum_value(t, th, g0, w=0.4):
    """Value of G_theta,t at its local extremum nearest g0 (zero of G'), divided by scale; and the place."""
    gs = [g0 + w*(j/8.0) for j in range(-8, 9)]
    d = [G(x, t, th, 1) for x in gs]
    best = None
    for j in range(16):
        if d[j]*d[j+1] < 0:
            x = root(gs[j], gs[j+1], t, th, 1)
            if best is None or abs(x - g0) < abs(best - g0): best = x
    if best is None: return None, None
    return G(best, t, th)*mp.exp(mp.pi*abs(best)/4), best

def collision_time(th, g0, t_lo, t_hi, tol=1e-9):
    """t in [t_lo, t_hi] at which G_theta,t has a double real zero near g0: the extremum value changes sign."""
    f_lo, x = extremum_value(t_lo, th, g0); f_hi, x2 = extremum_value(t_hi, th, g0)
    assert f_lo is not None and f_hi is not None and f_lo*f_hi < 0, (f_lo, f_hi)
    while t_hi - t_lo > tol:
        tm = (t_lo*f_hi - t_hi*f_lo)/(f_hi - f_lo)
        if not (t_lo + 0.02*(t_hi - t_lo) < tm < t_hi - 0.02*(t_hi - t_lo)): tm = (t_lo + t_hi)/2
        fm, xm = extremum_value(tm, th, float(x))
        if fm*f_lo > 0: t_lo, f_lo, x = tm, fm, xm
        else: t_hi, f_hi, x = tm, fm, xm
    return float((t_lo + t_hi)/2), float(x)

def complex_zero(th, t, guess):
    return mp.findroot(lambda z: G(z, t, th), guess, tol=mp.mpf(10)**-30)

def frozen_pair_time(y, ds):
    """Off-line pair at distance y (gamma units) from the line, real zeros at horizontal distances ds, frozen:
    d(y^2)/dt = -1/2 - y^2 sum 1/(d^2 + y^2); time to y = 0."""
    ds = np.array(ds, float); u = y*y; t = 0.0; n = 4000; du = u/n
    for k in range(n):
        um = u - (k + 0.5)*du
        t += du/(0.5 + um*np.sum(1/(ds**2 + um)))
    return t

def frozen_gap_time(a, c):
    """Real pair, half-gap a, frozen neighbours, c = (1/2) sum 1/(d_j^2 - a^2): d(a^2)/dt = 1/2 - 2 c a^2
    (gamma units); backwards a^2 = 0 at t = (1/(2c)) ln(1 - 4 c a^2); no collision if 4 c a^2 >= 1 (None)."""
    return float(np.log(1 - 4*c*a*a)/(2*c)) if 4*c*a*a < 1 else None

def prep(scratch):
    out = {}
    t0 = time.time()
    # sanity against the definition (mpmath's own L-function), three points
    err = 0
    for g in (3.3, 40.1, 110.7):
        s = mp.mpf(1)/2 + 1j*mp.mpf(g)
        ref = (5/mp.pi)**((s + 1)/2)*mp.gamma((s + 1)/2)*mp.dirichlet(s, CHI)/OMEGA
        val = A(g)
        err = max(err, abs(val - ref)/abs(ref))
    out['fourier_vs_definition_rel'] = float(err)
    TN = 130                                   # neighbours are taken up to 130, pairs up to T = 120
    g, v, imx = sweep(0, TN)
    out['imag_over_scale'] = imx
    zz = [float(root(a, b, 0, 0)) for a, b in brackets(g, v)]
    out['L_chi_zeros_130'] = zz
    out['L_chi_n_zeros_120'] = sum(1 for x in zz if abs(x) < T)
    # closest pairs of L(s, chi) (positive part) and L(s, chi-bar) (negative part)
    pairs = []
    for k in range(len(zz) - 1):
        gap = zz[k+1] - zz[k]; a = gap/2; m = (zz[k] + zz[k+1])/2
        # compression: d(a)/dt = 1/(4a) + (1/4) sum_j [1/(a - d_j) + 1/(a + d_j)] ~ 1/(4a) - a (1/2) sum 1/d_j^2
        if abs(m) > T: continue
        c = 0.5*sum(1/((m - x)**2 - a*a) for j, x in enumerate(zz) if j not in (k, k+1))
        pairs.append(dict(mid=m, gap=gap, two_body=-gap*gap/2, c=c, lehmer=4*c*a*a, frozen=frozen_gap_time(a, c)))
    pairs.sort(key=lambda p: p['gap'])
    out['closest_pairs'] = pairs[:10]
    # DH at t = 0
    th = float(mp.pi/4)
    f = family(v, th)
    dz = [float(root(a, b, 0, mp.pi/4)) for a, b in brackets(g, f)]
    out['DH_real_zeros'] = dz
    out['DH_n_real_120'] = sum(1 for x in dz if abs(x) < T)
    bad = [b for b in bad_extrema(g, f) if abs(b) < T]
    out['DH_bad_extrema'] = bad
    offs = []
    for b in bad:
        for y0 in (0.3, 0.1, 0.03):
            try:
                z = complex_zero(mp.pi/4, 0, mp.mpc(b, -y0))
            except Exception:
                continue
            if abs(z.real - b) < 0.5 and abs(z.imag) > 1e-6:
                y = abs(float(z.imag)); x = float(z.real)
                ds = [x - r for r in dz]
                offs.append(dict(gamma=x, sigma=0.5 + y, y=y, two_body=2*y*y,
                                 S=float(np.sum(1/(np.array(ds)**2 + y*y))),
                                 frozen=float(frozen_pair_time(y, ds))))
                break
    out['DH_off_pairs'] = offs
    out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(scratch, 'prep.json'), 'w'), indent=1)
    for k in ('fourier_vs_definition_rel', 'imag_over_scale', 'L_chi_n_zeros_120', 'DH_n_real_120', 'DH_bad_extrema', 'DH_off_pairs', 'closest_pairs', 'seconds'):
        print(k, out[k])

W = 120.4

def counts(g, f):
    m = np.abs(g) < W
    gg, ff = g[m], f[m]
    br = brackets(gg, ff)
    bad = bad_extrema(gg, ff)
    edge = [float((a + b)/2) for a, b in brackets(g, f) if abs(abs((a + b)/2) - W) < 0.5]
    return len(br), bad, edge

def flow(scratch):
    t0 = time.time()
    P = json.load(open(os.path.join(scratch, 'prep.json')))
    th = mp.pi/4
    out = {'window': W, 'convention': 'de Bruijn-Newman time t, e^{t u^2}, z = 2 gamma'}
    # --- DH return times
    off = {round(o['gamma'], 2): o for o in P['DH_off_pairs'] if o['gamma'] > 0}
    res = {}
    for key, lo, hi in ((85.7, 0.05, 0.25), (114.16, 0.01, 0.08)):
        o = off[key]
        ts, x = collision_time(th, o['gamma'], lo, hi)
        res[str(key)] = dict(sigma=o['sigma'], y=o['y'], two_body=o['two_body'], frozen=o['frozen'], S=o['S'],
                             t_star=ts, place=x, ratio_two_body=ts/o['two_body'], ratio_frozen=ts/o['frozen'])
        print('DH pair', key, res[str(key)], flush=True)
    out['DH_pairs'] = res
    # --- trajectory of the pair at 85.70
    o = off[85.7]; ts = res['85.7']['t_star']
    traj = []; z = mp.mpc(o['gamma'], -o['y'])
    for t in [0, 0.001] + [ts*k/10 for k in range(1, 10)] + [ts*0.95, ts*0.99]:
        z = complex_zero(th, t, z)
        traj.append(dict(t=t, x=float(z.real), y2=float(z.imag**2)))
    out['trajectory_85.7'] = traj
    slope = (traj[1]['y2'] - traj[0]['y2'])/0.001
    S_all = o['S'] + 0.020
    out['slope_y2_at_0'] = dict(measured=slope, predicted=-0.5 - o['y']**2*S_all, predicted_no_tail=-0.5 - o['y']**2*o['S'])
    print('slope', out['slope_y2_at_0'], flush=True)
    # --- control: candidates backwards
    cand = []
    for pr in sorted(P['closest_pairs'], key=lambda p: p['gap'])[:4]:
        tc, x = collision_time(0, pr['mid'], -0.45, -0.02)
        cand.append(dict(mid=pr['mid'], gap=pr['gap'], two_body=pr['two_body'], frozen=pr['frozen'], t_c=tc, place=x))
        print('control pair', cand[-1], flush=True)
    zz = np.array(P['L_chi_zeros_130'])
    k = int(np.argmin(np.abs((zz[:-1] + zz[1:])/2 - cand[0]['mid'])))
    D = 2*(zz[k+1] - zz[k]); o_ = np.delete(zz, [k, k+1])
    gk = float(np.sum(1/(2*zz[k] - 2*o_)**2 + 1/(2*zz[k+1] - 2*o_)**2))
    out['control_pairs'] = cand
    out['csv'] = dict(Delta2_g=D*D*gk, lambda_k=((1 - 1.25*D*D*gk)**0.8 - 1)/(8*gk))
    tc1 = max(c['t_c'] for c in cand)
    # --- sweeps
    ts114 = res['114.16']['t_star']
    tl = [0, 0.03, ts114 - 0.002, ts114 + 0.002, 0.06, 0.1, 0.15, ts - 0.002, ts + 0.002, 0.2, 0.3,
          -0.05, -0.1, -0.15, tc1 + 0.002, tc1 - 0.002, -0.2, -0.25, -0.3]
    sw = []
    for t in tl:
        g, v, imx = sweep(t, 121)
        n0, b0, e0 = counts(g, v)
        n1, b1, e1 = counts(g, family(v, float(th)))
        sw.append(dict(t=t, imag=imx, n_chi=n0, bad_chi=b0, edge_chi=e0, n_DH=n1, bad_DH=b1, edge_DH=e1))
        print('sweep t=%.6f  chi: n=%d bad=%s edge=%s | DH: n=%d bad=%s edge=%s  im=%.1e' % (t, n0, b0, e0, n1, b1, e1, imx), flush=True)
    out['sweeps'] = sw
    # --- values for the independent check
    pts = [(0.1, 0.0, 30.3), (0.1, float(th), 85.7), (0.19, float(th), 85.7), (0.3, 0.0, 110.2), (-0.1, 0.0, -85.1), (-0.2, float(th), 50.4)]
    out['check_values'] = [dict(t=t, theta=a, gamma=g, value=mp.nstr(G(g, t, a), 25)) for t, a, g in pts]
    out['seconds'] = time.time() - t0
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/study/r208.json'), 'w'), indent=1)
    json.dump(P, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/study/r208_prep.json'), 'w'), indent=1)

def explore():
    import math
    rows = []; g0 = -85.149
    for k in range(9):
        th = mp.pi*k/32
        t, x = collision_time(th if k else 0, g0, -0.3 if k < 5 else 0.08, 0.3, tol=1e-8)
        rows.append(dict(k=k, theta=float(th), eps=math.tan(float(th)), t=t, place=x)); g0 = x
        print(rows[-1], flush=True)
    json.dump(dict(note='exploratory, not registered: time at which the pair near gamma = -85.1 ... -85.6 of G_theta is a double real zero', rows=rows),
              open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/study/r208_explore.json'), 'w'), indent=1)

if __name__ == '__main__':
    if sys.argv[1] == 'explore': explore()
    if sys.argv[1] == 'prep': prep(sys.argv[2])
    if sys.argv[1] == 'flow': flow(sys.argv[2])
