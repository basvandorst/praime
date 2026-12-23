#!/usr/bin/env python3
"""Round 229: the corner function D(s) of the form-factor deficit of a truncated zero sum (degree 2), derived from
the swap term of the ratios recipe, checked on round 225's cells (known) and tested blind on three fresh curves.

Setting (rounds 220, 225; facts 2095, 2098): analytic normalisation, rho = 1/2 + i gamma, both signs of gamma,
u = ln x, R_T(u) = -sum_{|gamma|>T} e^{i gamma u}/rho (the tail of psi_f(x)/sqrt x), X = sqrt(y) R_T(u + ln y) - R_T(u),
y = 1 + delta, q = mean_W X^2 - V_delta(T) (V the exact diagonal mass of the tail), ell(g) = ln(sqrt N g/2 pi),
s(u) = ell(T) - u/2 = (1/2) ln(N T^2/(4 pi^2 x)).
  H0 (round 225, sharp corner):  E q = -(2/(pi T)) mean_W[ y D0(s(u + ln y)) + D0(s(u)) ] + lag,
                                 D0(s) = s + 1 (s >= 0), e^s (s < 0)
  H1 (this round):               D(s) = D0(s) + Dc(s) - (pi T/2) (prime diagonal - its smooth part),
     Dc(s) = -(1/(4 pi)) Re int_0^inf Zreg(r) e^{-2 i r s}/(1/2 + i r) dr,     Zreg(r) = Z(r) - 1/r^2,
     Z(r) = |zeta(1 + ir)|^2 prod_p E_p(ir) |1 - p^{-1-ir}|^2/(1 - 1/p)^2,      E_p(ir) = sum_{j >= -2} c_j(p)^2 p^{i j r},
     good p: c_j = p^{-j/2} (1 - 1/p)(lam_j - lam_{j+2}/p) (j >= -1; lam_j = lam_f(p^j), lam_{-1} = 0), c_{-2} = 1/p;
     bad p (multiplicative): c_j = lam^j p^{-j/2} (1 - lam^2/p) (j >= 0), c_{-1} = -lam p^{-1/2}.
  The lag term (same in H0 and H1; the form of round 225): + 2 sqrt(y) clag mean_W min(1, T/g*(u + ln(y)/2)),
     clag = ((y + 1) V_E - V_delta)/(2 sqrt y) = sum_{|gamma|>T} cos(gamma ln y)/|rho|^2 (exact, from the kept zeros).
Phases:
  theory : code checks; a_p to 1e6 (in memory only) -> Zreg tables; round 225's 80 cells under H1 (known data); a dry
           run of the fresh design on 11a, 37a (known data);
           per-cell predictions H0, H1 and covariances for the fresh curves -> r229_predictions.json  (BEFORE registration)
  fresh  : zeros of the fresh curves to height 1000 (PARI lfunzeros) and psi_f on the grid to 3e7 (one ellap pass) (AFTER)
  blind  : the registered statistics and rules -> r229_blind.json                                                    (AFTER)
Usage: r229.py <theory|fresh|blind> <scratch dir>
       (theory needs r220_grid.npz, r225_lam2.npz, r225_const.json, zeros_11a.npy, zeros_37a.npy of round 225 in the
       scratch dir; blind needs the output of fresh)
"""
import sys, os, json, math, time, hashlib, functools
import numpy as np
print = functools.partial(print, flush=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r220 as R
import r225 as Q

OUT = R.OUT
PI = math.pi
H, U0 = R.H, R.U0
# fresh curves (prime conductor, rank 0): Cremona 17a1, 19a1, 37b1 (chosen among 17a, 19a, 37b, 43a, 53a, 61a, 67a, 73a
# for the largest predicted separation of H0 and H1); a_p for p <= 13 and a_N from PARI (checked in theory)
FRESH = {'17a': dict(coef='[1,-1,1,-1,-14]', N=17, rank=0, eps=1, z1=None, ap=[-1, 0, -2, 4, 0, -2], bad=17, abad=1),
         '19a': dict(coef='[0,1,1,-9,-15]', N=19, rank=0, eps=1, z1=None, ap=[0, -2, 3, -1, 3, -4], bad=19, abad=1),
         '37b': dict(coef='[0,1,1,-23,-50]', N=37, rank=0, eps=1, z1=None, ap=[0, 1, 0, -1, 3, -4], bad=37, abad=1)}
R.CURVES.update(FRESH)
CUTSF = [250.0, 500.0, 1000.0]                 # cuts of the fresh curves; the zeros are computed to the last one
for _n in FRESH:
    Q.CUTS[_n] = CUTSF
XF = 3 * 10 ** 7                               # primes of the fresh curves up to here
JF = int(math.floor(math.log(XF / R.XLO) / H + 1e-9))
DELF = [0.1, 0.5, 1.5]                         # deltas of the fresh cells (no prime power within 0.4 of 1 + delta)
NWF = 6                                        # half-decade windows [1e4 10^(a/2), 1e4 10^((a+1)/2)), a = 0..5
RMAX, DR = 200.0, 0.02                         # r-grid of the swap integral (midpoints)
PEX, PMAX = 3000, 10 ** 6                      # exact local factors up to PEX, first order in 1/p up to PMAX
X2F = 10 ** 6                                  # prime diagonal of the fresh curves exact up to here, smooth beyond
ALL = ['11a', '37a', '17a', '19a', '37b']


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


# ---------------------------------------------------------------- the swap function Z(r)
def zeta1(r, N=2000):
    """zeta(1 + ir) by Euler-Maclaurin (r array, r > 0)"""
    s = 1 + 1j * r; ln = np.log(np.arange(1, N)); out = np.zeros(len(r), complex)
    for a in range(0, len(r), 2000):
        out[a:a + 2000] = np.exp(-np.outer(s[a:a + 2000], ln)).sum(1)
    Ns = np.exp(-s * math.log(N))
    return out + N * Ns / (s - 1) + Ns / 2 + s * Ns / (12 * N) - s * (s + 1) * (s + 2) * Ns / (720 * N ** 3)


def cj2(p, a, bad):
    """dict j -> c_j(p)^2 (analytic normalisation lam_1 = a/sqrt p), j >= -2 until p^-j < 1e-13"""
    p = float(p); l1 = a / math.sqrt(p); out = {}
    jmax = int(math.ceil(30.0 / math.log(p))) + 1
    if bad:
        for j in range(0, jmax + 1):
            out[j] = (l1 ** j * p ** (-j / 2) * (1 - l1 * l1 / p)) ** 2
        out[-1] = l1 * l1 / p
        return out
    lam = [0.0, 1.0, l1]                           # lam_{-1}, lam_0, lam_1
    for j in range(2, jmax + 3):
        lam.append(l1 * lam[-1] - lam[-2])
    out[-2] = 1 / p ** 2
    for j in range(-1, jmax + 1):
        out[j] = p ** (-j) * ((1 - 1 / p) * (lam[j + 1] - lam[j + 3] / p)) ** 2
    return out


def local_log(r, p, a, bad):
    """ln[ E_p(ir) |1 - p^{-1-ir}|^2/(1 - 1/p)^2 ] on the array r"""
    e = np.exp(1j * r * math.log(p)); E = np.zeros(len(r), complex)
    for j, c in cj2(p, a, bad).items():
        E += c * e ** j
    return np.log(E * np.abs(1 - 1 / (p * e)) ** 2 / (1 - 1 / p) ** 2)


def ztables(arith):
    """arith[name] = (primes, a_p, bad prime). Returns r (midpoints) and Zreg[name] = Z(r) - 1/r^2."""
    r = (np.arange(int(round(RMAX / DR))) + 0.5) * DR
    z2 = np.abs(zeta1(r)) ** 2
    lg = {n: np.zeros(len(r), complex) for n in arith}
    ps = next(iter(arith.values()))[0]
    for n, (pp, ap, bad) in arith.items():
        for p, a in zip(pp[pp <= PEX], ap[pp <= PEX]):
            lg[n] += local_log(r, int(p), int(a), int(p) == bad)
    big = ps > PEX; lp = np.log(ps[big].astype(float))
    w = {n: ((ap[big] / np.sqrt(pp[big])) ** 2 - 1) / pp[big] for n, (pp, ap, bad) in arith.items()}
    for a in range(0, len(r), 100):                       # first order: (lam_p^2 - 1)(2 cos(r ln p) - 2)/p
        cm = 2 * np.cos(np.outer(r[a:a + 100], lp)) - 2
        for n in arith:
            lg[n][a:a + 100] += cm @ w[n]
    return r, {n: z2 * np.exp(lg[n]) - 1 / r ** 2 for n in arith}


def dc_win(r, Zr, vmid, L):
    """window mean of Dc(s(u)) over u in a window of length L centred at u_mid; vmid = u_mid - 2 ell(T) = -2 s_mid"""
    ker = np.exp(1j * r * vmid) * np.sinc(r * L / (2 * PI)) / (0.5 + 1j * r)
    return -(1 / (4 * PI)) * float(np.real(np.sum(Zr * ker))) * DR


def psi_table(r, Zr, L, vg):
    """Psi_L(v) = Re int_0^RMAX Zreg(r) e^{irv} sinc(r L/2) dr on the grid vg (window mean of Y/2, Y the transform of Zreg)"""
    k = Zr * np.sinc(r * L / (2 * PI)) * DR; out = np.zeros(len(vg))
    for a in range(0, len(vg), 400):
        out[a:a + 400] = np.real(np.exp(1j * np.outer(vg[a:a + 400], r)) @ k)
    return out


def d0(s):
    s = np.asarray(s, float)
    return np.where(s >= 0, s + 1, np.exp(np.minimum(s, 0)))


# ---------------------------------------------------------------- arithmetic: a_p, the prime diagonal
def get_ap(pari, name, P):
    pari(f'E=ellinit({R.CURVES[name]["coef"]})')
    ap = np.array(str(pari(f'apply(p->ellap(E,p),primes([2,{P}]))'))[1:-1].split(','), dtype=np.int64)
    return ap


def s2_grid(ps, ap, bad, X2, Jtot):
    """C[j] = sum_{n <= x_j} Lam_f(n)^2/n for j = 0..Jtot (prime powers included), exact for x_j <= X2,
    continued by (u_j^2 - u_a^2)/2 beyond (the logic of r225.lam2_sums)."""
    m = ps <= X2; ps = ps[m]; ap = ap[m]
    lp = np.log(ps.astype(float)); t = ap / np.sqrt(ps)
    bins = np.zeros(Jtot + 2); s0 = np.full(len(ps), 2.0); s1 = t.copy(); q = ps.astype(float); k = 1
    act = np.ones(len(ps), dtype=bool)
    while act.any():
        if k == 1:
            val = t[act]
        else:
            new = t[act] * s1[act] - s0[act]
            s0[act], s1[act] = s1[act], new
            val = np.where(ps[act] == bad, t[act] ** k, new)
        idx = np.clip(np.ceil((np.log(q[act]) - U0) / H - 1e-9), 0, Jtot + 1).astype(np.int64)
        np.add.at(bins, idx, (val * lp[act]) ** 2 / q[act])
        q = q * ps; k += 1; act = q <= X2
    C = np.cumsum(bins)[:Jtot + 1]; u = U0 + H * np.arange(Jtot + 1)
    jx = int(math.floor((math.log(X2) - U0) / H))
    C[jx + 1:] = C[jx] + 0.5 * (u[jx + 1:] ** 2 - u[jx] ** 2)
    return C


def prime_term(C, j0, j1, k, y, L):
    """[y (S2(W + ln y) - smooth) + (S2(W) - smooth)]/L, S2(W) = sum of Lam_f^2/n over ln n in (u_j0, u_{j1-1}]"""
    u = lambda j: U0 + H * j
    a = (C[j1 - 1 + k] - C[j0 + k]) - 0.5 * (u(j1 - 1 + k) ** 2 - u(j0 + k) ** 2)
    b = (C[j1 - 1] - C[j0]) - 0.5 * (u(j1 - 1) ** 2 - u(j0) ** 2)
    return (y * a + b) / L


# ---------------------------------------------------------------- H1 corrections
def corr_tail(name, T, r, Zr, C, j0, j1, k):
    """(swap part, prime part) of E q under H1 minus E q under H0 for the tail above T on the window [j0, j1), shift k"""
    y = math.exp(k * H); L = (j1 - j0) * H; um = U0 + H * (j0 + j1 - 1) / 2; uH = 2 * float(Q.ell(name, T))
    sw = -(2 / (PI * T)) * (y * dc_win(r, Zr, um + k * H - uH, L) + dc_win(r, Zr, um - uH, L))
    return sw, Q.bandfac(('tail', T, math.inf)) * prime_term(C, j0, j1, k, y, L)


def corr_band(name, g, band, vg, psi, C, j0, j1, k):
    """the same for a band of zeros g (positive ordinates): sum over the zeros of (2/|rho|^2)(pi/ell)(1/(2 pi^2)) Psi_L"""
    y = math.exp(k * H); L = (j1 - j0) * H; um = U0 + H * (j0 + j1 - 1) / 2
    uH = 2 * Q.ell(name, g); wgt = 2 / (0.25 + g * g) * PI / Q.ell(name, g) / (2 * PI * PI)
    sw = float(np.sum(wgt * (y * np.interp(um + k * H - uH, vg, psi) + np.interp(um - uH, vg, psi))))
    return sw, Q.bandfac(band) * prime_term(C, j0, j1, k, y, L)


def fresh_windows():
    e = [int(math.ceil(a * math.log(10) / 2 / H - 1e-9)) for a in range(NWF + 1)]
    return [(e[a], e[a + 1]) for a in range(NWF)]


def nested_cov(name, j0, j1, dl):
    """covariance of (q_{T,delta}) over the cuts CUTSF and the deltas dl in one window: tails above T_a and T_b share
    the pairs above max(T_a, T_b) (random phases): C[(a,i),(b,j)] = cov_tail(max(T_a, T_b))[i, j] (hypothesis-B form)."""
    Lw = (j1 - j0) * H; um = U0 + H * (j0 + j1 - 1) / 2
    cs = [Q.cov_tail(name, T, dl, Lw, um, 'B')[0] for T in CUTSF]
    n = len(dl); C = np.zeros((len(CUTSF) * n, len(CUTSF) * n))
    for a in range(len(CUTSF)):
        for b in range(len(CUTSF)):
            C[a * n:(a + 1) * n, b * n:(b + 1) * n] = cs[max(a, b)]
    return C


def stats(mu0, mu1, Si, qv):
    """chi-squares and amplitudes for stacked vectors (lists of blocks)"""
    x0 = sum(float((q - a) @ S @ (q - a)) for a, S, q in zip(mu0, Si, qv))
    x1 = sum(float((q - b) @ S @ (q - b)) for b, S, q in zip(mu1, Si, qv))
    d2 = sum(float((b - a) @ S @ (b - a)) for a, b, S in zip(mu0, mu1, Si))
    amp = sum(float((b - a) @ S @ (q - a)) for a, b, S, q in zip(mu0, mu1, Si, qv)) / d2
    n1 = sum(float(b @ S @ b) for b, S in zip(mu1, Si))
    tot = sum(float(b @ S @ q) for b, S, q in zip(mu1, Si, qv)) / n1
    n0 = sum(float(a @ S @ a) for a, S in zip(mu0, Si))
    tot0 = sum(float(a @ S @ q) for a, S, q in zip(mu0, Si, qv)) / n0
    return dict(chi2_H0=x0, chi2_H1=x1, d2=d2, amp_corr=amp, amp_corr_se=1 / math.sqrt(d2), amp_H1=tot,
                amp_H1_se=1 / math.sqrt(n1), amp_H0=tot0, amp_H0_se=1 / math.sqrt(n0))


def cells_for(name, r, Zr, C):
    """per-window predictions (without the lag term) and covariance of the fresh design for one curve"""
    wins = fresh_windows(); dl = [R.dk(d) for d in DELF]; kf = [R.kshift(d) for d in DELF]
    assert wins[-1][1] - 1 + max(kf) <= JF
    cells = []
    for wi, (j0, j1) in enumerate(wins):
        uw = U0 + H * np.arange(j0, j1, 25); L = (j1 - j0) * H
        m0 = np.zeros((len(CUTSF), len(dl))); sw = np.zeros_like(m0); pr = np.zeros_like(m0)
        for a, T in enumerate(CUTSF):
            for i, (d, k) in enumerate(zip(dl, kf)):
                y = 1 + d; ly = k * H
                m0[a, i] = -float(np.mean(y * Q.def_tail(name, T, uw + ly) + Q.def_tail(name, T, uw)))
                sw[a, i], pr[a, i] = corr_tail(name, T, r, Zr, C, j0, j1, k)
        cov = nested_cov(name, j0, j1, dl)
        assert np.min(np.linalg.eigvalsh(cov)) > 0
        smid = [float(Q.ell(name, T)) - (U0 + H * (j0 + j1 - 1) / 2) / 2 for T in CUTSF]
        cells.append(dict(window=wi, j0=j0, j1=j1, x0=math.exp(U0 + j0 * H), x1=math.exp(U0 + (j1 - 1) * H), Lw=L, s_mid=smid,
                          mu_H0=m0.tolist(), swap=sw.tolist(), prime=pr.tolist(), mu_H1=(m0 + sw + pr).tolist(), cov=cov.tolist()))
    return cells


def measure(name, g, lam1, psi, cells, dl, kf):
    """q = mean_W X^2 - V_delta(T) for the tails above the cuts CUTSF, and the lag term, from the zeros g (positive
    ordinates up to the last cut), L'/L(1) and psi_f on the grid u_0..u_JF"""
    c = R.CURVES[name]; u = U0 + H * np.arange(JF + 1)
    c1 = 2 * lam1 + R.A_N(c['N']); lam0 = -(c1 - 2 - lam1)
    E = psi / np.exp(u / 2)
    Zs = -2 * c['rank'] - lam0 * np.exp(-u / 2) + 2 * np.exp(-u) + (2 / 3) * np.exp(-2 * u)
    RT = []; lo = 0.0
    for T in CUTSF:
        Zs = Zs + Q.zsum(u, g[(g > lo) & (g <= T)]); lo = T; RT.append(E - Zs)
    qs, lags = [], []
    for cell in cells:
        j0, j1 = cell['j0'], cell['j1']; uw = U0 + H * np.arange(j0, j1, 25)
        qq = np.zeros((len(CUTSF), len(dl))); lg = np.zeros_like(qq)
        for a, T in enumerate(CUTSF):
            gk = g[g <= T]; VE = c1 - 4 * c['rank'] - 2 * float(np.sum(1 / (0.25 + gk * gk)))
            for i, (d, k) in enumerate(zip(dl, kf)):
                y = 1 + d; V = Q.tail_mass(name, gk, d)
                qq[a, i] = float(np.mean(Q.shifted(RT[a], k, j0, j1) ** 2)) - V
                clag = ((y + 1) * VE - V) / (2 * math.sqrt(y))
                lg[a, i] = 2 * math.sqrt(y) * clag * float(np.mean(np.minimum(1.0, T / Q.gstar(name, uw + k * H / 2))))
        qs.append(qq.tolist()); lags.append(lg.tolist())
    return qs, lags


def cell_stats(cells, qs, lags, lag=True):
    f = 1.0 if lag else 0.0
    mu0 = [np.array(c['mu_H0']).ravel() + f * np.array(l).ravel() for c, l in zip(cells, lags)]
    mu1 = [np.array(c['mu_H1']).ravel() + f * np.array(l).ravel() for c, l in zip(cells, lags)]
    return stats(mu0, mu1, [np.linalg.inv(np.array(c['cov'])) for c in cells], [np.array(q).ravel() for q in qs])


def print_cells(name, cells, dl, qs, lags):
    print(f'== {name}: window, cut, s_mid: ' + ('q measured | ' if qs else '') + 'H0 | H1 | sd   (deltas ' + ', '.join(f'{d:.3f}' for d in dl) +
          ('; lag term included)' if qs else '; lag term not included)'))
    for ci, cell in enumerate(cells):
        sd = np.sqrt(np.diag(np.array(cell['cov']))).reshape(len(CUTSF), len(dl))
        for a, T in enumerate(CUTSF):
            lg = lags[ci][a] if lags else [0.0] * len(dl)
            print(f'   W{cell["window"]+1} [{cell["x0"]:.3g}, {cell["x1"]:.3g}) T {T:5.0f} s {cell["s_mid"][a]:+.2f}: ' +
                  (' '.join(f'{v:+.5f}' for v in qs[ci][a]) + ' | ' if qs else '') +
                  ' '.join(f'{v + w:+.5f}' for v, w in zip(cell['mu_H0'][a], lg)) + ' | ' +
                  ' '.join(f'{v + w:+.5f}' for v, w in zip(cell['mu_H1'][a], lg)) + ' | ' + ' '.join(f'{v:.5f}' for v in sd[a]))


# ---------------------------------------------------------------- phase: theory
def theory(scr):
    from scipy.stats import chi2 as c2, ncx2, norm
    import mpmath
    ok = True; chk = []; t00 = time.time()
    pari = R.get_pari()
    # ---- checks of constants (checklist 5)
    for name in ALL:
        c = R.CURVES[name]
        pari(f'E=ellinit({c["coef"]})')
        N = int(pari('ellglobalred(E)[1]')); a6 = [int(v) for v in pari('apply(p->ellap(E,p),primes(6))')]
        aN = int(pari(f'ellap(E,{N})')); rn = int(pari('ellrootno(E)'))
        chk.append((f'{name}: conductor {N} (ellglobalred), a_p (p <= 13) {a6}, a_N = {aN}, root number {rn}',
                    N == c['N'] and a6 == c['ap'] and aN == c['abad'] and rn == c['eps']))
    for name, z1 in (('11a', 6.36261389), ('37a', 5.00317001)):
        g = Q.get_zeros(scr, name)
        chk.append((f'{name}: first zero {g[0]:.8f} (reference {z1})', abs(g[0] - z1) < 2e-8))
    p225 = json.load(open(os.path.join(OUT, 'r225_predictions.json'))); b225 = json.load(open(os.path.join(OUT, 'r225_blind.json')))
    qm = b225['q']['11a']['tail'][0][0]; mb = p225['objects']['11a']['bands']['tail']['cells'][0]['mu_B'][0]
    chk.append((f'round 225 ramp value, 11a T = 1500 delta = 0.1 W1: measured {qm:+.5f}, sharp {mb:+.5f} (-0.00208 / -0.00216)',
                abs(qm + 0.00208) < 6e-6 and abs(mb + 0.00216) < 6e-6))
    rr = np.array([0.3, 1.7, 14.134725, 77.7])
    zz = zeta1(rr); zm = [complex(mpmath.zeta(mpmath.mpc(1, float(v)))) for v in rr]
    chk.append((f'zeta(1+ir) Euler-Maclaurin against mpmath: {max(abs(a - b) for a, b in zip(zz, zm)):.1e}',
                max(abs(a - b) for a, b in zip(zz, zm)) < 1e-10))
    # local factor: Parseval sum c_j^2 = 1 and winding sum j c_j^2 = 0 (so Z has no 1/r term); brute-force definition
    worst = 0.0; wbf = 0.0
    for name in ALL:
        c = R.CURVES[name]
        for p, a in zip([2, 3, 5, 7, 11, 13], c['ap']):
            cc = cj2(p, a, p == c['bad'])
            worst = max(worst, abs(sum(cc.values()) - 1), abs(sum(j * v for j, v in cc.items())))
            # brute force: c_j = sum_k mu_f(p^k) lam_f(p^(k+j)) p^(-k-j/2), k = 0, 1, 2
            l1 = a / math.sqrt(p); lam = [1.0, l1]
            for _ in range(60):
                lam.append(l1 * lam[-1] - lam[-2] if p != c['bad'] else l1 * lam[-1])
            mu = [1.0, -l1, 1.0 if p != c['bad'] else 0.0]
            for j in range(-2, 12):
                bf = sum(mu[k] * lam[k + j] * p ** (-k - j / 2) for k in range(3) if k + j >= 0)
                wbf = max(wbf, abs(bf * bf - cc.get(j, 0.0)))
    chk.append((f'local factors: |sum c_j^2 - 1| and |sum j c_j^2| at most {worst:.1e}; closed form against the definition {wbf:.1e}',
                worst < 1e-11 and wbf < 1e-12))
    # ---- arithmetic and Z tables
    ps = np.array(str(pari(f'primes([2,{PMAX}])'))[1:-1].split(','), dtype=np.int64)
    chk.append((f'pi(1e6) = {len(ps)} (78498)', len(ps) == 78498))
    arith = {}
    for name in ALL:
        ap = get_ap(pari, name, PMAX)
        assert np.all(ap * ap <= 4 * ps + 1) and [int(v) for v in ap[:6]] == R.CURVES[name]['ap']
        arith[name] = (ps, ap, R.CURVES[name]['bad'])
    t0 = time.time()
    r, Z = ztables(arith)
    print(f'Z tables: {len(r)} points to r = {RMAX:g}, {time.time()-t0:.0f}s')
    np.savez(os.path.join(scr, 'r229_ztab.npz'), r=r, **{'Zreg_' + n: Z[n] for n in ALL})
    con = {}
    for name in ALL:
        pp, ap, bad = arith[name]; l2 = (ap / np.sqrt(pp)) ** 2
        # residue of L(s, f x f) at 1 over the Euler product: R = prod_p L_p(1)(1 - 1/p), good p: 1/((1-1/p)(1 - (l2-2)/p + 1/p^2)) ... sym^2 factor
        good = pp != bad
        lsym = float(np.sum(-np.log(1 - (l2[good] - 2) / pp[good] + 1 / pp[good] ** 2)))    # ln L(1, sym^2) over good p <= 1e6
        Mv = float(np.prod((1 - (l2[good] - 1) / pp[good]) ** 2) * (1 - 1 / bad ** 2) ** 2 / (1 - 1 / bad) ** 2)
        con[name] = dict(Zreg0=float(np.real(Z[name][0])), Zreg_r1=[float(np.real(Z[name][49])), float(np.imag(Z[name][49]))],
                         lnL_sym2_good=lsym, mean_Z=Mv, mean_Z_numeric=float(np.mean((Z[name] + 1 / r ** 2)[2500:]).real))
        print(f'   {name}: Zreg(0.01) = {Z[name][0].real:+.4f}{Z[name][0].imag:+.4f}i, Zreg(0.99) = {Z[name][49].real:+.4f}{Z[name][49].imag:+.4f}i, '
              f'mean of Z (product) {Mv:.4f}, on [50, 200] {con[name]["mean_Z_numeric"]:.4f}, ln L(1, sym^2) (good p <= 1e6) {lsym:+.4f}')
        chk.append((f'{name}: Zreg finite at r -> 0 (Z r^2 -> 1): Zreg(0.01) - Zreg(0.03) = {abs(Z[name][0] - Z[name][1]):.1e}',
                    abs(Z[name][0] - Z[name][1]) < 5e-2))
    # truncation of the r-integral: RMAX = 200 against 100 on a half-decade window at the corner
    for name in ('11a', '17a'):
        a = dc_win(r, Z[name], 0.0, math.log(10) / 2); b = dc_win(r[:5000], Z[name][:5000], 0.0, math.log(10) / 2)
        chk.append((f'{name}: window mean of Dc at the corner, r to 200 / 100: {a:+.5f} / {b:+.5f}', abs(a - b) < 2e-3))
    # ---- the corner function (table; window means over 0.5 in u = 0.25 in s)
    stab = np.arange(3.0, -4.01, -0.25); Dtab = {n: [dc_win(r, Z[n], -2 * s, 0.5) for s in stab] for n in ALL}
    print('== D(s) = D0(s) + Dc(s), means over 0.25 in s:  s, D0, Dc for ' + ', '.join(ALL))
    for i, s in enumerate(stab):
        print(f'   {s:+.2f}  {float(d0(s)):.4f}  ' + '  '.join(f'{Dtab[n][i]:+.4f}' for n in ALL))
    # ---- known data: round 225's 80 cells (main deltas; bands from the zeros, tails from the primes)
    lam2 = Q.lam2_sums(scr)
    blks = Q.blocks(p225, ['11a', '37a'], 'main'); ks = p225['kshift'][:4]
    vg = np.arange(-5.0, 8.5, 0.004); psis = {}
    mu0, mu1, mu1s, Si, qv, lab = [], [], [], [], [], []
    known_rows = []
    for (name, bname, wi), mu, cov, M in blks:
        w = p225['windows'][wi]; j0, j1 = w['j0'], w['j1']; info = p225['objects'][name]['bands'][bname]
        sw = np.zeros(4); pr = np.zeros(4)
        for i, k in enumerate(ks):
            if bname == 'tail':
                sw[i], pr[i] = corr_tail(name, info['Ta'], r, Z[name], lam2[name], j0, j1, k)
            else:
                key = (name, round(w['Lw'], 6))
                if key not in psis:
                    psis[key] = psi_table(r, Z[name], w['Lw'], vg)
                g = Q.get_zeros(scr, name); g = g[(g > info['Ta']) & (g <= info['Tb'])]
                sw[i], pr[i] = corr_band(name, g, (bname, info['Ta'], info['Tb']), vg, psis[key], lam2[name], j0, j1, k)
        q = np.array(b225['q'][name][bname][wi][:4])
        mu0.append(mu['B']); mu1.append(mu['B'] + sw + pr); mu1s.append(mu['B'] + sw); Si.append(cov['iB']); qv.append(q); lab.append((name, bname, wi))
        known_rows.append(dict(object=name, band=bname, window=wi, q=q.tolist(), H0=mu['B'].tolist(), swap=sw.tolist(), prime=pr.tolist(),
                               H1=(mu['B'] + sw + pr).tolist(), sd=np.sqrt(np.diag(cov['B'])).tolist()))
    kn = stats(mu0, mu1, Si, qv); kn_s = stats(mu0, mu1s, Si, qv)
    thr80 = float(c2.ppf(0.99, 80))
    byb = {}
    for a, b, S, q, (name, bname, wi) in zip(mu0, mu1, Si, qv, lab):
        e = byb.setdefault(name + '/' + bname, [0.0, 0.0]); e[0] += float((q - a) @ S @ (q - a)); e[1] += float((q - b) @ S @ (q - b))
    print(f'== known data (round 225, 80 cells; NOT blind): chi2 H0 (sharp) {kn["chi2_H0"]:.1f}, H1 {kn["chi2_H1"]:.1f} '
          f'(swap term only: {kn_s["chi2_H1"]:.1f}); 0.99 quantile {thr80:.2f}')
    print('   by object/band (16 dof each): ' + ', '.join(f'{k_} {v[0]:.1f} -> {v[1]:.1f}' for k_, v in byb.items()))
    print(f'   amplitude of the correction H1 - H0: {kn["amp_corr"]:+.3f} +- {kn["amp_corr_se"]:.3f} (d^2 = {kn["d2"]:.1f}); '
          f'amplitude of H1: {kn["amp_H1"]:.3f} +- {kn["amp_H1_se"]:.3f}; of H0: {kn["amp_H0"]:.3f} +- {kn["amp_H0_se"]:.3f}')
    chk.append((f'round 225 chi-square of the sharp form reproduced: {kn["chi2_H0"]:.2f} (117.1)', abs(kn['chi2_H0'] - 117.1) < 0.06))
    print('== known tail cells: object, window, delta: q | H0 | H1 (swap, prime) | sd')
    for row in known_rows:
        if row['band'] == 'tail':
            for i in (0, 3):
                print(f'   {row["object"]} W{row["window"]+1} {p225["deltas"][i]:.2f}: {row["q"][i]:+.5f} | {row["H0"][i]:+.5f} | {row["H1"][i]:+.5f} '
                      f'({row["swap"][i]:+.5f}, {row["prime"][i]:+.6f}) | {row["sd"][i]:.5f}')
    # the D table of round 225 (post hoc there; delta = 0.05, unit windows) against H1, pooled in the same bins
    k05 = R.kshift(0.05); y05 = math.exp(k05 * H); nb = int(round(1.0 / H)); Drows = []
    for name in ('11a', '37a'):
        rows = b225['Dtable'][name]; i = 0
        for T in Q.CUTS[name]:
            for a in range(0, R.J - k05 + 1 - nb, nb):
                row = rows[i]; i += 1; assert row['T'] == T
                sw, pr = corr_tail(name, T, r, Z[name], lam2[name], a, a + nb, k05)
                Drows.append(dict(object=name, T=T, s=row['s'], D=row['D'], D0=row['D_sharp'], sd=row['sd'],
                                  D1=row['D_sharp'] - (sw + pr) * PI * T / (2 * (y05 + 1))))
    print('== D(s) of round 225 (delta = 0.05, unit windows in u; 45 cells) pooled in its bins: s-bin, cells, measured, sharp D0, derived D1, se')
    Dbins = []
    for lo, hi in ((1.0, 2.1), (0.5, 1.0), (0.0, 0.5), (-0.5, 0.0), (-1.0, -0.5), (-1.5, -1.0), (-2.2, -1.5), (-3.4, -2.2)):
        rs = [x for x in Drows if lo <= x['s'] < hi]; w = np.array([1 / x['sd'] ** 2 for x in rs])
        f = lambda key: float(np.sum(w * np.array([x[key] for x in rs])) / np.sum(w))
        Dbins.append(dict(lo=lo, hi=hi, n=len(rs), D=f('D'), D0=f('D0'), D1=f('D1'), se=float(1 / math.sqrt(np.sum(w)))))
        print(f'   [{lo:+.1f}, {hi:+.1f}): {len(rs):2d}  {f("D"):+.3f}  {f("D0"):+.3f}  {f("D1"):+.3f}  {Dbins[-1]["se"]:.3f}')
    # ---- fresh curves: per-cell predictions
    dl = [R.dk(d) for d in DELF]; kf = [R.kshift(d) for d in DELF]
    fresh = {}; mu0, mu1, Si = [], [], []
    for name in FRESH:
        pp, ap, bad = arith[name]
        cells = cells_for(name, r, Z[name], s2_grid(pp, ap, bad, X2F, JF))
        for cell in cells:
            mu0.append(np.array(cell['mu_H0']).ravel()); mu1.append(np.array(cell['mu_H1']).ravel()); Si.append(np.linalg.inv(np.array(cell['cov'])))
        fresh[name] = dict(N=R.CURVES[name]['N'], cells=cells)
        print_cells(name, cells, dl, None, None)
    # dry run of the fresh design on the known curves (cuts 250, 500, 1000, half-decade windows; NOT blind): tests the code path of `blind`
    dry = {}; con5 = json.load(open(os.path.join(scr, 'r225_const.json'))); g220 = np.load(os.path.join(scr, 'r220_grid.npz'))
    for name in ('11a', '37a'):
        cells = cells_for(name, r, Z[name], lam2[name][:JF + 1])
        g = Q.get_zeros(scr, name)
        qs, lags = measure(name, g[g <= CUTSF[-1]], con5[name]['lam1'], g220['psi_' + name][:JF + 1], cells, dl, kf)
        st = cell_stats(cells, qs, lags)
        dry[name] = dict(q=qs, lag=lags, stats=st, H0=[c_['mu_H0'] for c_ in cells], H1=[c_['mu_H1'] for c_ in cells])
        print_cells(name, cells, dl, qs, lags)
        print(f'   dry run {name} (known data): chi2 H0 {st["chi2_H0"]:.1f}, H1 {st["chi2_H1"]:.1f} on {NWF * len(CUTSF) * len(dl)}; '
              f'amplitude of the correction {st["amp_corr"]:+.3f} +- {st["amp_corr_se"]:.3f}; of H1 {st["amp_H1"]:.3f} +- {st["amp_H1_se"]:.3f}')
    ncell = sum(len(m) for m in mu0)
    d2 = sum(float((b - a) @ S @ (b - a)) for a, b, S in zip(mu0, mu1, Si)); d = math.sqrt(d2)
    n1 = sum(float(b @ S @ b) for b, S in zip(mu1, Si)); n0 = sum(float(a @ S @ a) for a, S in zip(mu0, Si))
    c01 = sum(float(b @ S @ a) for a, b, S in zip(mu0, mu1, Si))
    thr = float(c2.ppf(0.99, ncell)); margin = 0.0
    rules = dict(ncell=ncell, chi2_threshold=thr, d2=d2, margin=margin,
                 R1_pass_given_H1=0.99, R1_pass_given_H0=float(ncx2.cdf(thr, ncell, d2)),
                 R1_H0_pass_given_H1=float(ncx2.cdf(thr, ncell, d2)),
                 R2_pass_given_H1=float(norm.cdf((d2 - margin) / (2 * d))), R2_pass_given_H0=float(norm.cdf((-d2 - margin) / (2 * d))),
                 R3_halfwidth=2.576 / d, R3_pass_given_H1=0.99, R3_pass_given_H0=float(norm.cdf(2.576 - d) - norm.cdf(-2.576 - d)),
                 R4_halfwidth=2.576 / math.sqrt(n1), R4_mean_given_H0=c01 / n1,
                 R4_pass_given_H0=float(norm.cdf(2.576 - (1 - c01 / n1) * math.sqrt(n1)) - norm.cdf(-2.576 - (1 - c01 / n1) * math.sqrt(n1))))
    print(f'== fresh rules: {ncell} cells; 0.99 quantile {thr:.2f}; d^2 = (H1-H0)^T S^-1 (H1-H0) = {d2:.2f} (d = {d:.2f})')
    for k_, v in rules.items():
        print(f'   {k_}: {v:.4f}' if isinstance(v, float) else f'   {k_}: {v}')
    pred = dict(grid=dict(h=H, U0=U0, JF=JF, XF=XF), cuts=CUTSF, deltas_nominal=DELF, deltas=dl, kshift=kf, fresh=fresh, rules=rules,
                constants=con, D_table=dict(s=stab.tolist(), D0=[float(d0(s)) for s in stab], Dc=Dtab),
                dry_run=dry, known=dict(stats=kn, stats_swap_only=kn_s, threshold=thr80, by_band=byb, rows=known_rows, Dbins=Dbins),
                params=dict(RMAX=RMAX, DR=DR, PEX=PEX, PMAX=PMAX, X2F=X2F))
    pf = os.path.join(OUT, 'r229_predictions.json')
    json.dump(pred, open(pf, 'w'), indent=0)
    print(f'r229_predictions.json sha256 {sha(pf)}')
    print(f'r229.py sha256 {sha(os.path.abspath(__file__))}')
    for nm, good in chk:
        print(f'   [{"ok" if good else "FAIL"}] {nm}'); ok &= bool(good)
    print(f'time {time.time()-t00:.0f}s')
    print('RESULT theory:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: fresh (after the registration)
def fresh(scr):
    pari = R.get_pari(); ok = True; con = {}
    for name, c in FRESH.items():
        t0 = time.time()
        pari(f'E=ellinit({c["coef"]})'); pari('L=lfuncreate(E)')
        zf = os.path.join(scr, f'r229_zeros_{name}.npy'); TMAX = CUTSF[-1]
        if not os.path.exists(zf):
            np.save(zf, np.array([float(v) for v in pari(f'lfunzeros(L,{TMAX})')]))
        z = np.load(zf); g = z[(z > 0) & (z <= TMAX)]; ncen = int(np.sum(z == 0))
        lam1 = float(pari('lfun(L,3/2,1)/lfun(L,3/2)'))
        nexp = TMAX / PI * math.log(math.sqrt(c['N']) * TMAX / (2 * PI * math.e))
        good = ncen == c['rank'] and abs(len(g) + ncen / 2 - nexp) < 3 and np.min(np.diff(g)) > 1e-3
        ok &= bool(good); con[name] = dict(lam1=lam1, nzeros=len(g), ncentral=ncen, first=float(g[0]))
        print(f'{name}: {len(g)} zeros in (0, {TMAX:g}] + {ncen} central (density count {nexp:.2f}), first {g[0]:.8f}, '
              f'smallest gap {np.min(np.diff(g)):.4f}, L\'/L(1) = {lam1:.10f}, {time.time()-t0:.0f}s  [{"ok" if good else "FAIL"}]')
    json.dump(con, open(os.path.join(scr, 'r229_const.json'), 'w'))
    # psi_f on the grid u_j = ln 1e4 + j h, j <= JF (x_j <= 3e7): one ellap pass
    gf = os.path.join(scr, 'r229_grid.npz'); t0 = time.time(); names = list(FRESH)
    for name in names:
        pari(f'E{name[:2]}=ellinit({FRESH[name]["coef"]})')
    bins = {k: np.zeros(JF + 1) for k in names}; nprimes = 0; small = {}; chunk = 2 * 10 ** 6
    for a in range(0, XF, chunk):
        b = min(a + chunk, XF)
        ps = np.array(str(pari(f'v=primes([{a + 1},{b}])'))[1:-1].split(','), dtype=np.int64)
        lp = np.log(ps.astype(float)); idx = np.maximum(np.ceil((lp - U0) / H - 1e-9), 0).astype(np.int64)
        nprimes += len(ps); keep = idx <= JF
        for name in names:
            ap = np.array(str(pari(f'apply(p->ellap(E{name[:2]},p),v)'))[1:-1].split(','), dtype=np.int64)
            assert np.all(ap * ap <= 4 * ps + 1)
            np.add.at(bins[name], idx[keep], (ap / np.sqrt(ps) * lp)[keep])
            if a == 0:
                m = ps <= 10 ** 4; small[name] = (ps[m], ap[m])
                assert [int(v) for v in ap[:6]] == FRESH[name]['ap']
    for name in names:
        c = FRESH[name]
        for p, a_p in zip(*small[name]):
            p = int(p); t = a_p / math.sqrt(p); lpp = math.log(p); s0, s1 = 2.0, t; q, k = p * p, 2
            while q <= XF:
                if p == c['bad']:
                    val = t ** k
                else:
                    s0, s1 = s1, t * s1 - s0; val = s1
                i = max(int(math.ceil((math.log(q) - U0) / H - 1e-9)), 0)
                if i <= JF:
                    bins[name][i] += val * lpp
                q *= p; k += 1
    np.savez(gf, **{'psi_' + k: np.cumsum(v) for k, v in bins.items()})
    good = nprimes == 1857859; ok &= good
    print(f'primes to 3e7: {nprimes} (exact 1857859); x_JF = {math.exp(U0 + JF * H):.1f}; time {time.time()-t0:.0f}s  [{"ok" if good else "FAIL"}]')
    print('RESULT fresh:', 'PASS' if ok else 'FAIL')
    return ok


# ---------------------------------------------------------------- phase: blind
def blind(scr):
    pf = os.path.join(OUT, 'r229_predictions.json'); pred = json.load(open(pf))
    print(f'r229_predictions.json sha256 {sha(pf)}')
    con = json.load(open(os.path.join(scr, 'r229_const.json'))); grid = np.load(os.path.join(scr, 'r229_grid.npz'))
    dl = pred['deltas']; kf = pred['kshift']; ru = pred['rules']
    res = dict(pred_sha256=sha(pf), q={}, lag={}, const=con, by={})
    cells_all, qs_all, lags_all = [], [], []
    for name in FRESH:
        z = np.load(os.path.join(scr, f'r229_zeros_{name}.npy')); g = z[(z > 0) & (z <= CUTSF[-1])]
        cells = pred['fresh'][name]['cells']
        qs, lags = measure(name, g, con[name]['lam1'], grid['psi_' + name], cells, dl, kf)
        res['q'][name] = qs; res['lag'][name] = lags; res['by'][name] = cell_stats(cells, qs, lags)
        cells_all += cells; qs_all += qs; lags_all += lags
        print_cells(name, cells, dl, qs, lags)
    for name in FRESH:
        s_ = res['by'][name]
        print(f'   {name}: chi2 H0 {s_["chi2_H0"]:.1f}, H1 {s_["chi2_H1"]:.1f} on {NWF * len(CUTSF) * len(dl)}; amplitude of the correction '
              f'{s_["amp_corr"]:+.3f} +- {s_["amp_corr_se"]:.3f}; of H1 {s_["amp_H1"]:.3f} +- {s_["amp_H1_se"]:.3f}')
    st = cell_stats(cells_all, qs_all, lags_all); stn = cell_stats(cells_all, qs_all, lags_all, lag=False)
    r1 = st['chi2_H1'] <= ru['chi2_threshold']; r1b = st['chi2_H0'] <= ru['chi2_threshold']
    r2 = st['chi2_H0'] - st['chi2_H1'] >= ru['margin']
    r3 = abs(st['amp_corr'] - 1) <= ru['R3_halfwidth']; r4 = abs(st['amp_H1'] - 1) <= ru['R4_halfwidth']
    res['stats'] = st; res['stats_without_lag'] = stn
    res['rules'] = dict(R1=bool(r1), R1_H0_within_limit=bool(r1b), R2=bool(r2), R3=bool(r3), R4=bool(r4))
    print(f'R1: chi2 of H1 = {st["chi2_H1"]:.1f} on {ru["ncell"]} cells, limit {ru["chi2_threshold"]:.2f}: {"PASS" if r1 else "FAIL"}'
          f'   (H0: {st["chi2_H0"]:.1f}: {"within" if r1b else "above"} the limit)')
    print(f'R2: chi2(H0) - chi2(H1) = {st["chi2_H0"] - st["chi2_H1"]:+.1f} (margin {ru["margin"]:g}; expected +-{ru["d2"]:.1f}, sd {2 * math.sqrt(ru["d2"]):.1f}): {"PASS" if r2 else "FAIL"}')
    print(f'R3: amplitude of the correction = {st["amp_corr"]:+.3f} +- {st["amp_corr_se"]:.3f} (bounds 1 +- {ru["R3_halfwidth"]:.3f}): {"PASS" if r3 else "FAIL"}')
    print(f'R4: amplitude of H1 = {st["amp_H1"]:.3f} +- {st["amp_H1_se"]:.3f} (bounds 1 +- {ru["R4_halfwidth"]:.3f}; H0 amplitude {st["amp_H0"]:.3f}): {"PASS" if r4 else "FAIL"}')
    print(f'without the lag term: chi2 H0 {stn["chi2_H0"]:.1f}, H1 {stn["chi2_H1"]:.1f}, amplitude of the correction {stn["amp_corr"]:+.3f}')
    json.dump(res, open(os.path.join(OUT, 'r229_blind.json'), 'w'), indent=0)
    print('RESULT blind: PASS (all statistics computed and written; the rule lines above carry the verdict)')
    return True


if __name__ == '__main__':
    modes = {'theory': theory, 'fresh': fresh, 'blind': blind}
    if len(sys.argv) != 3 or sys.argv[1] not in modes:
        print('usage: r229.py <theory|fresh|blind> <scratch dir>'); sys.exit(2)
    if not os.path.isdir(sys.argv[2]):
        print('scratch dir does not exist:', sys.argv[2]); sys.exit(2)
    if sys.argv[1] == 'theory' and not all(os.path.exists(os.path.join(sys.argv[2], f)) for f in ('r220_grid.npz', 'r225_lam2.npz', 'r225_const.json', 'zeros_11a.npy', 'zeros_37a.npy')):
        print('theory needs r220_grid.npz, r225_lam2.npz, r225_const.json, zeros_11a.npy, zeros_37a.npy of round 225 in the scratch dir'); sys.exit(2)
    if sys.argv[1] == 'blind' and not all(os.path.exists(os.path.join(sys.argv[2], f)) for f in ('r229_grid.npz', 'r229_const.json')):
        print('blind needs the output of `r229.py fresh` in the scratch dir'); sys.exit(2)
    sys.exit(0 if modes[sys.argv[1]](sys.argv[2]) else 1)
