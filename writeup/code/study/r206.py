#!/usr/bin/env python3
"""Round 206: a fragility law for the critical line.

Family F_theta(s) = cos(theta) omega^-1 L(s, chi) + sin(theta) omega L(s, chi-bar), chi mod 5, chi(2) = i,
omega = exp(i arctan kappa); theta = 0 is L(s, chi), theta = pi/4 is the Davenport-Heilbronn function.
Registered in writeup/data/study/preregister/round206.txt.

Usage: r206.py <scratch dir> [T_max] [step]      (scratch holds the cached grid; output JSON goes to
writeup/data/study/r206.json).  L is evaluated in numpy by Euler-Maclaurin per residue class."""
import sys, os, json, time
import numpy as np
from scipy.special import loggamma, digamma

CHI = np.array([0, 1, 1j, -1j, -1])
KAPPA = (np.sqrt(10 - 2*np.sqrt(5)) - 2)/(np.sqrt(5) - 1)
OMEGA = np.exp(1j*np.arctan(KAPPA))
B2K = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6, -3617/510, 43867/798, -174611/330,
       854513/138, -236364091/2730]

def L_pair(s, c=2.5):
    """L(s, chi) and L(s, chi-bar): sum over n < 5M plus the Euler-Maclaurin tail of each class 5m + a."""
    s = np.asarray(s, dtype=complex)
    tmax = np.max(np.abs(s.imag))
    M = int(max(12, np.ceil(c*tmax/(2*np.pi))))
    n = np.arange(1, 5*M)
    E = np.exp(-np.outer(s, np.log(n)))
    w = CHI[n % 5]
    L1 = E @ w
    L2 = E @ np.conj(w)
    del E
    for a in range(1, 5):
        x = 5.0*M + a
        xs = np.exp(-s*np.log(x))
        tail = x*xs/(5*(s - 1)) + xs/2
        poch = s.copy(); fact = 2.0; xp = xs/x
        for k in range(1, len(B2K) + 1):
            tail += B2K[k-1]/fact*5.0**(2*k-1)*poch*xp
            poch = poch*(s + 2*k - 1)*(s + 2*k)
            fact *= (2*k + 1)*(2*k + 2)
            xp = xp/x**2
        L1 += CHI[a]*tail
        L2 += np.conj(CHI[a])*tail
    return L1, L2

def vartheta(t):
    return 0.5*t*np.log(5/np.pi) + loggamma(0.75 + 0.5j*t).imag

def gfun(t):
    """d/dt ln |(5/pi)^((s+1)/2) Gamma((s+1)/2)| at s = 1/2 + it  =  -(1/2) Im psi(3/4 + it/2)."""
    return -0.5*digamma(0.75 + 0.5j*t).imag

def grid(scratch, T, h):
    """Z_1(t), Z_2(t) = Z_1(-t) on t = h, 2h, ..., T (cached)."""
    fn = os.path.join(scratch, 'grid_%d_%g.npz' % (T, h))
    if os.path.exists(fn):
        d = np.load(fn); return d['t'], d['z1'], d['z2'], float(d['imag'])
    t = h*np.arange(1, int(round(T/h)) + 1)
    z1 = np.empty(len(t)); z2 = np.empty(len(t)); im = 0.0
    i = 0
    while i < len(t):
        terms = 5*max(12, 2.5*t[min(i + 2000, len(t) - 1)]/(2*np.pi))
        nb = int(max(50, min(2000, 2.5e6/terms)))
        tt = t[i:i+nb]
        L1, L2 = L_pair(0.5 + 1j*tt)
        e = np.exp(1j*vartheta(tt))
        a = e*L1/OMEGA; b = e*L2*OMEGA
        im = max(im, np.abs(a.imag).max(), np.abs(b.imag).max())
        z1[i:i+nb] = a.real; z2[i:i+nb] = b.real
        i += nb
    np.savez(fn, t=t, z1=z1, z2=z2, imag=im)
    return t, z1, z2, im

def deriv(z, h):
    """6th-order central difference; the 3 points at each end are copied from the neighbours."""
    d = np.zeros_like(z)
    c = [3/4, -3/20, 1/60]
    for k in (1, 2, 3):
        d[3:-3] += c[k-1]*(z[3+k:len(z)-3+k] - z[3-k:len(z)-3-k])
    d /= h
    d[:3] = d[3]; d[-3:] = d[-4]
    return d

def critical(t, Z, D):
    """Critical points of the completed function (zeros of D = Z' + g Z): position, value of Z there
    (cubic Hermite with Z' = D - g Z ~ D near the point; a quadratic correction suffices) and the sign
    of D' (+1: minimum of the completed function, -1: maximum)."""
    i = np.nonzero(D[:-1]*D[1:] < 0)[0]
    i = i[(i > 3) & (i < len(t) - 5)]
    fr = D[i]/(D[i] - D[i+1])
    h = t[1] - t[0]
    tc = t[i] + fr*h
    # Z at tc: cubic through the 4 points i-1 .. i+2 (Lagrange)
    x = fr
    v = (-x*(x-1)*(x-2)/6*Z[i-1] + (x+1)*(x-1)*(x-2)/2*Z[i] - (x+1)*x*(x-2)/2*Z[i+1] + (x+1)*x*(x-1)/6*Z[i+2])
    sg = np.sign(D[i+1] - D[i])
    return tc, v, sg

def analyse(t, Z, D):
    """line zeros (sign changes of Z along the critical points) and bad extrema (v * sign D' > 0)."""
    tc, v, sg = critical(t, Z, D)
    zc = tc[1:][v[:-1]*v[1:] < 0]            # one zero between two critical points of opposite value sign
    bad = v*sg > 0
    return tc, v, sg, zc, tc[bad], v[bad]

def newton(F, s0, steps=40):
    """vectorised secant-free Newton with a numerical derivative"""
    s = np.array(s0, dtype=complex)
    lo, hi = s.imag.min() - 3, s.imag.max() + 3
    for _ in range(steps):
        f = F(s); d = (F(s + 1e-6) - f)/1e-6
        st = f/np.where(d == 0, 1, d)
        st = st/np.maximum(1, np.abs(st)/0.5)          # damped: steps of at most 0.5
        s = s - st
        s = np.clip(s.real, -3, 8) + 1j*np.clip(s.imag, lo, hi)
    return s, np.abs(F(s))

def Ftheta(th, flip=False):
    """F_theta(s); flip: the function at conj-reflected heights, i.e. t -> -t (roles of chi, chi-bar swapped)."""
    c, s_ = np.cos(th), np.sin(th)
    def F(s):
        L1, L2 = L_pair(s)
        return (c*L2*OMEGA + s_*L1/OMEGA) if flip else (c*L1/OMEGA + s_*L2*OMEGA)
    return F

def box_search(th, flip, tlo, thi, dt=0.25):
    """off-line zeros (Re s > 0.5 + 1e-6) of F_theta with tlo < t < thi, by Newton from a grid of starts"""
    F = Ftheta(th, flip)
    found = []
    ts = np.arange(max(tlo, 0.3), thi, dt)
    for blk in range(0, len(ts), 400):
        tb = ts[blk:blk+400]
        for sig in (0.6, 0.8, 1.1, 1.6):
            z, r = newton(F, sig + 1j*tb, 25)
            ok = (r < 1e-9) & (z.real > 0.5 + 1e-6) & (z.imag > tlo) & (z.imag < thi) & (z.real < 6)
            found += list(z[ok])
    out = []
    for z in sorted(found, key=lambda w: w.imag):
        if not out or abs(z - out[-1]) > 1e-6:
            if all(abs(z - w) > 1e-6 for w in out): out.append(z)
    return out

def main():
    scratch = sys.argv[1]
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 8000.0
    h = float(sys.argv[3]) if len(sys.argv) > 3 else 0.025
    t0 = time.time()
    t, z1, z2, im = grid(scratch, int(T), h)
    tgrid = time.time() - t0
    g = gfun(t)
    d1 = deriv(z1, h) + g*z1; d2 = deriv(z2, h) + g*z2
    res = {'T_max': T, 'step': h, 'grid_seconds': tgrid, 'max_imag_part': im, 'kappa': KAPPA,
           'omega_arg': float(np.angle(OMEGA))}
    thetas = [0.002*(np.pi/(4*0.002))**(k/19) for k in range(20)]
    res['thetas'] = thetas
    # reference counts
    ref = {}
    for nm, (Z, D) in {'1': (z1, d1), '2': (z2, d2)}.items():
        tc, v, sg, zc, tb, vb = analyse(t, Z, D)
        ref[nm] = zc
        main_term = vartheta(T)/np.pi
        res['ref' + nm] = {'line_zeros': len(zc), 'bad_extrema': len(tb), 'vartheta_over_pi': float(main_term),
                           'grid_sign_changes': int(np.sum(Z[:-1]*Z[1:] < 0)),
                           'min_gap': float(np.min(np.diff(zc))), 'first_zero': float(zc[0])}
    def rho(x): return np.log(5*np.maximum(x, 3)/(2*np.pi))/(2*np.pi)
    # replicas: name -> (base Z, base D, perturbing Z, perturbing D, sign, reference zeros, flip)
    reps = {'A': (z1, d1, z2, d2, +1, ref['1'], False), 'B': (z1, d1, z2, d2, -1, ref['1'], False),
            'C': (z2, d2, z1, d1, +1, ref['2'], True), 'D': (z2, d2, z1, d1, -1, ref['2'], True)}
    rows = []
    for k, th in enumerate(thetas):
        for nm, (Zb, Db, Zp, Dp, sgn, zref, flip) in reps.items():
            c, s_ = np.cos(th), sgn*np.sin(th)
            Z = c*Zb + s_*Zp; D = c*Db + s_*Dp
            tc, v, sg, zc, tb, vb = analyse(t, Z, D)
            row = {'k': k, 'theta': th, 'eps': float(np.tan(th)), 'rep': nm,
                   'line_zeros': len(zc), 'N_off': (len(zref) - len(zc))/2, 'B': len(tb),
                   'N_off_half': (np.sum(zref <= T/2) - np.sum(zc <= T/2))/2,
                   'B_half': int(np.sum(tb <= T/2)), 'bad_t': [float(x) for x in tb[:400]]}
            # first exit: confirm the first bad extremum by a complex zero
            row['T1'] = None
            if len(tb):
                F = Ftheta(sgn*th, flip)
                for j in range(min(len(tb), 3)):
                    i0 = np.searchsorted(t, tb[j])
                    zpp = (Z[i0+1] - 2*Z[i0] + Z[i0-1])/h**2
                    delta = np.sqrt(abs(2*vb[j]/zpp)) if zpp != 0 else 0.01
                    z, r = newton(F, np.array([0.5 + max(delta, 1e-4) + 1j*tb[j]]), 40)
                    if r[0] < 1e-9 and z[0].real > 0.5 + 1e-7 and abs(z[0].imag - tb[j]) < 1.0:
                        row['T1'] = float(z[0].imag); row['beta1'] = float(z[0].real); row['res1'] = float(r[0])
                        row['T1_extremum'] = float(tb[j]); row['T1_which_bad'] = j
                        row['N_at_T1'] = int(np.sum(zref <= z[0].imag))
                        row['deficit_below_T1'] = float((np.sum(zref <= tb[j] - 3) - np.sum(zc <= tb[j] - 3))/2)
                        break
            # zeros far from the line leave no bad extremum: if pairs are already missing below the
            # candidate (or there is no candidate), search the box below it (up to 400) by Newton
            Ts = [T/8, T/4, T/2, T]
            row['N_off_at'] = [float((np.sum(zref <= x) - np.sum(zc <= x))/2) for x in Ts]
            top = row['T1'] if row['T1'] else T
            dfc = row.get('deficit_below_T1', row['N_off'])
            row['flag'] = bool(dfc >= 1)
            if dfc >= 1:
                lower = box_search(sgn*th, flip, 0.0, min(top, 400) - 1e-3)
                row['box_lower'] = [[float(w.real), float(w.imag)] for w in lower[:20]]
                if lower:
                    row['T1_first_bad'] = row['T1']
                    row['T1'] = float(lower[0].imag); row['beta1'] = float(lower[0].real)
                    row['N_at_T1'] = int(np.sum(zref <= row['T1']))
            rows.append(row)
    res['rows'] = rows
    # K1: all off-line zeros of DH (theta = pi/4, rep A) below 180
    res['K1'] = [[float(w.real), float(w.imag)] for w in box_search(np.pi/4, False, 0.0, 180.0)]
    # controls
    ctl = []
    nsh = int(round(137.5/h)); n = len(t) - nsh
    X = z1[nsh:]; DX = deriv(z1, h)[nsh:] + g[:n]*X
    Y = d1; DY = deriv(d1, h) + g*d1
    tcr, vr, sgr, zref_c1, _, _ = analyse(t[:n], z1[:n], d1[:n])
    for k, th in enumerate(thetas):
        for sgn in (+1, -1):
            c, s_ = np.cos(th), sgn*np.sin(th)
            tc, v, sg, zc, tb, vb = analyse(t[:n], c*z1[:n] + s_*X, c*d1[:n] + s_*DX)
            ctl.append({'ctl': 'C1', 'k': k, 'eps': float(np.tan(th)), 'sign': sgn, 'N_ref': len(zref_c1),
                        'N_off': (len(zref_c1) - len(zc))/2, 'B': len(tb)})
            tc, v, sg, zc, tb, vb = analyse(t, c*z1 + s_*Y, c*d1 + s_*DY)
            ctl.append({'ctl': 'C2', 'k': k, 'eps': float(np.tan(th)), 'sign': sgn, 'N_ref': len(ref['1']),
                        'N_off': (len(ref['1']) - len(zc))/2, 'B': len(tb),
                        'bad_t': [float(x) for x in tb[:20]], 'bad_v': [float(x) for x in vb[:20]]})
    res['controls'] = ctl
    res['seconds'] = time.time() - t0
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', 'r206.json')
    if len(sys.argv) > 4: out = sys.argv[4]
    json.dump(res, open(out, 'w'), indent=0)
    print('grid %.0fs total %.0fs; ref zeros %d / %d; vartheta/pi %.2f' % (
        tgrid, res['seconds'], len(ref['1']), len(ref['2']), res['ref1']['vartheta_over_pi']))

if __name__ == '__main__':
    main()
