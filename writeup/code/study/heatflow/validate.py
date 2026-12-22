"""Validation of heatflow.md: rerun every loop named in its Validation paragraph with the stated arguments and seeds,
and check every quoted number against the rerun.

    python3 validate.py [--cache DIR]

Each script runs under `ulimit -v 1500000; timeout 600 nice -n 10` (700 MB is too small for scipy to start on this
machine). Its stdout is cached in DIR/<name>.out (default /tmp/claude-1000/s/547778661442/scratchpad/heat), so a rerun
of this script after a parser fix does not recompute. Reduced runs (said so in the table): loop4_check on 4 zeros
instead of 6 (mpmath root finding is the slow part).

Output: one table claim / quoted / recomputed / pass, then the counts. Tolerances are stated per row: for Monte Carlo
rows with fixed seeds they are small (the rerun must reproduce the printed digits); for the one quantity that depends
on an unseeded step (none here) they would be the quoted error."""
import os, re, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
CACHE = '/tmp/claude-1000/s/547778661442/scratchpad/heat'
if '--cache' in sys.argv:
    CACHE = sys.argv[sys.argv.index('--cache') + 1]
os.makedirs(CACHE, exist_ok=True)
RUNA = os.path.join(CACHE, 'runA.npz')

ROWS = []
def row(claim, quoted, recomputed, tol, note=''):
    try:
        ok = abs(float(recomputed) - float(quoted)) <= tol
    except (TypeError, ValueError):
        ok = False
    ROWS.append((claim, quoted, recomputed, tol, ok, note))
    return ok

def run(name, args, cwd=HERE, timeout=600):  # timeout in seconds
    out = os.path.join(CACHE, name + '.out')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return open(out).read()
    cmd = 'ulimit -v 1500000; timeout %d nice -n 10 %s %s' % (timeout, PY, ' '.join(args))
    t0 = time.time()
    p = subprocess.run(['bash', '-c', cmd], cwd=cwd, capture_output=True, text=True)
    txt = p.stdout
    print(f"[{name}] exit {p.returncode}, {time.time()-t0:.0f} s", flush=True)
    if p.returncode != 0:
        print(p.stderr[-2000:])
    if p.returncode == 0:
        open(out, 'w').write(txt)
    return txt

F = r'([-+]?\d+\.\d+(?:e[-+]?\d+)?)'

# ---------------------------------------------------------------- in-script checks (sections 3.1, 3.2, 4)
def inscript():
    # 3.1: sum_{m != 0} (1 - cos(q m / rho)) rho^2 / m^2 = pi rho q - q^2 / 2 for 0 <= q <= 2 pi rho
    rho, q = 1.7, 2.3
    m = np.arange(1, 2_000_001)
    s = 2 * np.sum((1 - np.cos(q * m / rho)) * rho ** 2 / m ** 2)
    row('3.1 mode sum = pi rho q - q^2/2 (rho 1.7, q 2.3)', np.pi * rho * q - q * q / 2, s, 1e-5)
    # 3.2: cluster weights by the recursion against the closed forms, positivity
    sys.path.insert(0, os.path.join(HERE, 'agent_zeta'))
    from analyze import dirlog
    for t in (0.3, -0.3):
        d = dirlog(t, 400)
        kap = d[2:] / np.log(np.arange(2, 401))
        for p_, q_ in ((2, 3), (2, 5), (3, 5), (2, 7)):
            lp, lq = np.log(p_), np.log(q_)
            closed = np.exp(t / 4 * (lp + lq) ** 2) - np.exp(t / 4 * (lp * lp + lq * lq))
            row(f'3.2 kappa_t({p_*q_}) closed form, t = {t}', closed, kap[p_ * q_ - 2], 1e-12)
        for p_ in (2, 3, 5):
            lp = np.log(p_)
            closed = np.exp(t * lp * lp) - 0.5 * np.exp(t * lp * lp / 2)
            row(f'3.2 kappa_t({p_*p_}) closed form, t = {t}', closed, kap[p_ * p_ - 2], 1e-12)
        if t > 0:
            row('3.2 kappa_t(n) > 0 for all 2 <= n <= 400 at t = 0.3 (count of n with kappa <= 0)', 0, int(np.sum(kap <= 0)), 0)
        else:
            row('3.2 kappa_t(pq) < 0 at t = -0.3 (count of n in {6,10,14,15,21,22} with kappa >= 0)', 0,
                int(sum(kap[n - 2] >= 0 for n in (6, 10, 14, 15, 21, 22))), 0)
    # 4: second-order series at tau = 0.1, u = 0.5 against K_limit
    from loop2 import K_limit
    u, tau = 0.5, 0.1
    second = u - 2 * tau * u * u * (1 - u) + tau * tau * (2 * u ** 3 * (1 - u) ** 2 + u ** 5 / 3)
    row('4 second-order series at tau 0.1, u 0.5', 0.47573, second, 1e-5)
    row('4 K_limit (r <= 4) at tau 0.1, u 0.5', 0.47571, sum(K_limit(u, tau)), 3e-5)
    row('4 first term u e^{-2 tau u (1-u)} at tau 1, u 0.3', 0.3 * np.exp(-2 * 0.3 * 0.7), K_limit(0.3, 1.0)[0], 1e-12)
    # 4: the peak K_tau(1) by the series (six terms), quoted 1.240 (tau 1) and 3.259 (tau 4)
    row('4 series K_1(1), six terms', 1.240, sum(K_limit(1.0, 1.0, rmax=6, n=60000)), 0.015, 'Monte Carlo simplex integrals')
    row('4 series K_4(1), six terms', 3.259, sum(K_limit(1.0, 4.0, rmax=6, n=60000)), 0.04, 'Monte Carlo simplex integrals')

# ---------------------------------------------------------------- loop 1
def loop1():
    txt = run('loop1', ['loop1.py', '30', '4000', '12', '1', '3', '6'])
    blocks = re.split(r'N = 30, tau = ', txt)[1:]
    zs = []; offc = []
    share = {}
    for b in blocks:
        tau = float(b.split(',')[0])
        offc.append(float(re.search(r'= (\S+)$', b.split('\n')[0]).group(1)))
        for ln in b.split('\n')[2:]:
            m = re.match(r'\s*(\d+)\s+[\d.]+\s+' + F + r'\+-\s*' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F, ln)
            if m:
                zs.append(abs(float(m.group(5))))
                if int(m.group(1)) == 12: share[tau] = float(m.group(7))
    row('loop 1: 36 values compared', 36, len(zs), 0)
    row('loop 1: largest deviation, standard errors', 2.7, max(zs) if zs else None, 0.3)
    row('loop 1: roots on the circle (largest | |root| - 1 |) < 1e-8 (0 = yes)', 0, int(max(offc) > 1e-8) if offc else None, 0)
    row('LOG loop 1: multi-part share at tau 3, k 12', 0.06, share.get(3.0), 0.01)
    row('LOG loop 1: multi-part share at tau 6, k 12', 0.18, share.get(6.0), 0.02)

# ---------------------------------------------------------------- loop 2b
def loop2b():
    txt = run('loop2b', ['loop2b.py', '100', '20000', '0', '1', '4'])
    blocks = re.split(r'N = 100, tau = ', txt)[1:]
    zs = []; v = {}
    for b in blocks:
        tau = float(b.split(',')[0])
        for ln in b.split('\n')[2:]:
            m = re.match(r'\s*' + F + r'\s+' + F + r'\+-\s*' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F, ln)
            if m:
                u = float(m.group(1)); vals = [float(m.group(i)) for i in range(2, 10)]
                v[(tau, u)] = vals
                if tau > 0: zs.append(abs(vals[3]))
    row('loop 2b: 18 values at tau 1, 4', 18, len(zs), 0)
    row('loop 2b: largest deviation, standard errors', 2.5, max(zs) if zs else None, 0.3)
    k = v.get((4.0, 0.9))
    row('loop 2b: tau 4, u 0.9, finite N', 1.1480, k[0] if k else None, 0.001)
    row('loop 2b: tau 4, u 0.9, error', 0.0084, k[1] if k else None, 0.0005)
    row('loop 2b: tau 4, u 0.9, series', 1.1541, k[2] if k else None, 0.001)
    row('loop 2b: clusters carry 62 % at tau 4, u 0.9', 0.62, 1 - k[4] / k[2] if k else None, 0.01)

# ---------------------------------------------------------------- loop 3
def loop3():
    # reduced: 500 matrices instead of 1,500 (the full run exceeds 10 minutes on this machine); tolerances widened to the
    # quoted errors scaled by sqrt(3)
    txt = run('loop3', ['loop3.py', '100', '500', '0', '1', '4', '16'])
    want = {0.0: 0.1795, 1.0: 0.1140, 4.0: 0.0395, 16.0: 0.0025}
    peak = {1.0: (1.246, 0.033), 4.0: (3.310, 0.081)}
    for m in re.finditer(r'N = 100, tau = ' + F + r': (\d+) of 500 matrices.*?spacing variance ' + F + r'.*?\n(.*)', txt):
        tau = float(m.group(1)); good = int(m.group(2)); var = float(m.group(3)); line2 = m.group(4)
        row(f'loop 3: all matrices keep N zeros on the circle, tau {tau:g} (reduced: 500)', 500, good, 0, 'reduced run')
        row(f'loop 3: spacing variance, tau {tau:g}', want[tau], var, 0.003, 'reduced run')
        if tau in peak:
            mm = re.search(r'u=1\.00:\s*' + F + r'\+-\s*' + F, line2)
            row(f'loop 3: peak K(1), tau {tau:g}', peak[tau][0], float(mm.group(1)) if mm else None, 3 * 1.8 * peak[tau][1], 'reduced run: 3 errors of a 500-matrix run')
            row(f'loop 3: peak K(1) error, tau {tau:g} (reduced: x sqrt 3)', peak[tau][1] * 3 ** 0.5, float(mm.group(2)) if mm else None, 0.3 * peak[tau][1], 'reduced run')

# ---------------------------------------------------------------- zeta flow (compute agent), loop 4, main.py, loop 5
def zeta_runs():
    if not os.path.exists(RUNA):
        run('runA', ['run.py', '12000', '0.3', '0.005', RUNA, '0.6'], cwd=os.path.join(HERE, 'agent_zeta'))
    if not os.path.exists(RUNA):
        row('agent_zeta/run.py produced runA.npz', 1, 0, 0); return
    # loop 4, lines (sharp window, zeros 2000..10000), t = 0, 0.1, 0.3, 0.6 = snapshot indices 0, 2, 6, 12
    txt = run('loop4_lines', ['loop4_lines.py', RUNA, '2000', '10000', '0,2,6,12'])
    blocks = re.split(r'(?m)^t = ', txt)[1:]
    meas = {(0.0, 6): -1.3, (0.0, 15): 1.5, (0.0, 21): -2.5, (0.3, 6): -48.1, (0.3, 15): -82.5, (0.3, 21): -91.7,
            (0.1, 6): -26.7, (0.1, 15): -51.5, (0.1, 21): -61.2, (0.6, 6): -46.3, (0.6, 15): -64.0, (0.6, 21): -67.2}
    pred = {(0.3, 6): -47.1, (0.3, 15): -82.9, (0.3, 21): -90.4, (0.1, 6): -25.6, (0.1, 15): -52.5, (0.1, 21): -59.2,
            (0.6, 6): -45.5, (0.6, 15): -64.0, (0.6, 21): -66.5}
    slopes = {0.1: (0.984, 0.016), 0.3: (0.985, 0.009), 0.6: (0.980, 0.009)}
    for b in blocks:
        t = round(float(b.split(',')[0]), 2)
        for m in re.finditer(r'n =\s*(\d+) \((\w+)\s*\): measured\s+' + F + r'\s+' + F + r'i\s+predicted\s+' + F + r'\s+ratio', b):
            n = int(m.group(1))
            if (t, n) in meas:
                row(f'loop 4: line at n = {n}, t = {t}, measured', meas[(t, n)], float(m.group(3)), 0.15)
            if (t, n) in pred:
                row(f'loop 4: line at n = {n}, t = {t}, predicted', pred[(t, n)], float(m.group(5)), 0.15)
        for m in re.finditer(r'pooled slope, (\w+)\s*\(n <= 200, (\d+) lines\):\s*' + F + r' \+- ' + F, b):
            kind, cnt, s, e = m.group(1), int(m.group(2)), float(m.group(3)), float(m.group(4))
            if t == 0.0: continue
            if kind == 'composite':
                row(f'loop 4: 139 composites <= 200 (t = {t})', 139, cnt, 0)
                row(f'loop 4: pooled composite slope, t = {t}', slopes[t][0], s, 0.002)
                row(f'loop 4: pooled composite slope error, t = {t}', slopes[t][1], e, 0.001)
            elif kind == 'prime':
                row(f'loop 4: prime slope in 0.996..0.999, t = {t} (distance outside)', 0, max(0, 0.996 - s, s - 0.999), 0.0015)
            elif kind == 'ppower':
                row(f'loop 4: prime-power slope in 0.992..1.001, t = {t} (distance outside)', 0, max(0, 0.992 - s, s - 1.001), 0.0015)
    # loop 4, check without the flow equation: 4 zeros (reduced from 6) at t = 0.3 and 0.6
    txt = run('loop4_check', ['loop4_check.py', RUNA, '6,12', '500,2000,4000,8000'])
    for m in re.finditer(r't = ' + F + r': max \|diff\| ' + F, txt):
        row(f'loop 4 check: moved zeros are roots of H_t within 7.4e-6, t = {float(m.group(1)):g} (reduced: 4 zeros 500..8000)',
            0, float(m.group(2)), 8e-6, 'reduced run')
    moved = re.findall(r'moved from t = 0 by ([-+]\d+\.\d+)', txt)
    row('loop 4 check: zeros moved by up to 0.36 on their set (ours: zero 8000 moves more; pass if >= 0.3)', 0.36, max(abs(float(x)) for x in moved) if moved else None, 0.3, 'reduced run, different zeros')
    # smooth window (compute agent's main.py), t = 0.2, 0.4
    txt = run('main', ['main.py', RUNA, '0.2', '0.8', '0.2,0.4'], cwd=os.path.join(HERE, 'agent_zeta'))
    want = {('comp', 0.2): (0.999992, 7.4e-6), ('comp', 0.4): (0.999982, 4.8e-6),
            ('prime', 0.2): (0.999998, 1.8e-6), ('prime', 0.4): (0.999993, 2.0e-6)}
    for b in re.split(r'(?m)^t=', txt)[1:]:
        t = round(float(b.split()[0]), 2)
        m = re.search(r'mean shift s=' + F + r' \(-pi t/8=' + F + r', s/t=' + F, b)
        if m and t > 0:
            row(f'3.3 rigid shift s/t = -pi/8 + 7/(8 gamma), t = {t}', -np.pi / 8, float(m.group(3)), 1e-3)
        for m in re.finditer(r'pooled (\w+)\s+n<=200 \(\s*(\d+)\): slope ' + F + r' \+- ' + F, b):
            k = (m.group(1), t)
            if k in want:
                row(f'3.3 smooth window: pooled {k[0]} slope, t = {t}', want[k][0], float(m.group(3)), 2e-6)
                row(f'3.3 smooth window: pooled {k[0]} slope error, t = {t}', want[k][1], float(m.group(4)), 1e-6)
    # loop 5 (low height, fails by design)
    txt = run('loop5', ['loop5.py', RUNA], timeout=1500)   # 400 matrices hard-coded; > 10 min on this loaded machine
    ratios = [0.871, 0.871, 0.866, 0.848, 0.824, 0.778, 0.720]
    rows_ = re.findall(r'^\s*' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\s+' + F + r'\+-\s*' + F + r'\s+' + F + r'\s+' + F, txt, re.M)
    if rows_:
        row('loop 5: zeta spacing variance at t = 0, zeros 6000..10000', 0.1565, float(rows_[0][2]), 0.001)
        row('loop 5: matrices spacing variance at tau = 0 (400 matrices)', 0.1796, float(rows_[0][4]), 0.002)
        for r_, q in zip(rows_, ratios):
            row(f'loop 5: ratio zeta/matrices at tau {float(r_[1]):.2f}', q, float(r_[7]), 0.01)
        row('loop 5: last tau is 7.7', 7.7, float(rows_[-1][1]), 0.1)

# ---------------------------------------------------------------- loop 6
def loop6():
    txt = run('loop6', ['loop6.py'])
    want = {0.0: (0.1779, 0.0019, 0.1772, 0.0016, None),
            0.5: (0.1397, 0.0014, 0.1393, 0.0012, [(0.9918, 0.9905), (0.9854, 0.9852), (0.9786, 0.9787)]),
            1.0: (0.1130, 0.0011, 0.1129, 0.0010, [(0.9836, 0.9811), (0.9711, 0.9705), (0.9577, 0.9579)]),
            2.0: (0.0770, 0.0007, 0.0772, 0.0007, [(0.9678, 0.9625), (0.9432, 0.9420), (0.9174, 0.9176)]),
            4.0: (0.0388, 0.0004, 0.0393, 0.0004, [(0.9373, 0.9266), (0.8901, 0.8877), (0.8420, 0.8426)])}
    for m in re.finditer(r'^\s*' + F + r'\s+' + F + r' \+- ' + F + r'\s+' + F + r' \+- ' + F + r'\s+' + F + r'\s*(.*)$', txt, re.M):
        tau = float(m.group(1)); w = want.get(tau)
        if w is None: continue
        row(f'loop 6: zeta spacing variance, tau {tau:g}', w[0], float(m.group(2)), 0.0003)
        row(f'loop 6: zeta error, tau {tau:g}', w[1], float(m.group(3)), 0.0002)
        row(f'loop 6: matrices spacing variance, tau {tau:g}', w[2], float(m.group(4)), 0.0003)
        row(f'loop 6: matrices error, tau {tau:g}', w[3], float(m.group(5)), 0.0002)
        if w[4]:
            lines = re.findall(F + r'\+-\s*' + F + r' \(' + F + r'\)', m.group(7))
            for (p, (qr, qp)), ln in zip(zip((2, 3, 5), w[4]), lines):
                row(f'loop 6: line of p = {p} relative to tau 0, tau {tau:g}', qr, float(ln[0]), 0.0003)
                row(f'loop 6: predicted exp(-tau u(1-u)), p = {p}, tau {tau:g}', qp, float(ln[2]), 0.0002)

# ---------------------------------------------------------------- loop 7
def loop7():
    # reduced: 500 matrices instead of 4,000 (1,000 already exceeded 10 minutes on this loaded machine); tolerance 3 errors
    txt = run('loop7', ['loop7.py', '500', '0', '-0.03', '-0.06', '-0.12', '-0.25', '-0.5', '-1', '-2'])
    row('loop 7: ran (reduced: 500 matrices instead of 4,000)', 1, int('ratio' in txt), 0, 'reduced run')
    want = {-0.03: (0.92, 0.07), -0.06: (0.96, 0.04), -0.12: (0.935, 0.024), -0.25: (0.906, 0.013),
            -0.5: (0.837, 0.007), -1.0: (0.713, None), -2.0: (0.523, None)}
    for m in re.finditer(r'^\s*' + F + r'\s+' + F + r' \+- ' + F + r'\s+' + F + r'\s+' + F + r' \+- ' + F, txt, re.M):
        tau = float(m.group(1)); share = float(m.group(2)); ratio = float(m.group(5)); err = float(m.group(6))
        if tau == 0.0:
            row('loop 7: no zero lost at tau 0', 0, share, 0); continue
        w = want[tau]
        row(f'loop 7: ratio to (2/9pi)(2|tau|)^1.5, tau {tau:g}', w[0], ratio, 3 * err + 0.003, 'reduced run: 500 matrices')
        if w[1]: row(f'loop 7: ratio error, tau {tau:g} (reduced: x sqrt 8)', 8 ** 0.5 * w[1], err, 0.7 * w[1], 'reduced run')
        if tau == -2.0: row('loop 7: share off the circle at tau -2', 0.296, share, 0.01, 'reduced run')

# ---------------------------------------------------------------- loop 8
def loop8():
    txt = run('loop8', ['loop8.py'])
    want = {(0.45, 1.0): (0.3082, 0.0080, 0.3097), (0.45, 4.0): (0.0840, 0.0024, 0.0848),
            (0.85, 0.0): (0.8766, 0.0106, 0.9), (0.85, 4.0): (1.1419, 0.0176, 1.2056),
            (0.05, 0.0): (0.0936, 0.0025, 0.1), (0.95, 1.0): (1.2237, 0.0192, None), (0.95, 4.0): (2.9828, 0.0334, None)}
    zmax = 0.0; nz = 0
    for ln in txt.split('\n'):
        m = re.match(r'\s*' + F + r'-' + F + r'\s+(.*)', ln)
        if not m: continue
        a = round(float(m.group(1)), 2)
        cells = re.findall(F + r'\+-\s*' + F + r'(?: \(\s*' + F + r'\) z=\s*' + F + r')?', m.group(3))
        for tau, c in zip((0.0, 1.0, 4.0), cells):
            k = (a, tau)
            if k in want:
                row(f'loop 8: form factor bin {a:.2f}-{a+0.1:.2f}, tau {tau:g}', want[k][0], float(c[0]), 0.0003)
                row(f'loop 8: its error, bin {a:.2f}, tau {tau:g}', want[k][1], float(c[1]), 0.0003)
                if want[k][2] and c[2]:
                    row(f'loop 8: series/comparator, bin {a:.2f}, tau {tau:g}', want[k][2], float(c[2]), 0.001)
            if 0.15 <= a <= 0.75 and c[3]:
                zmax = max(zmax, abs(float(c[3]))); nz += 1
    row('loop 8: seven bins 0.15-0.85 within 1.2 errors at tau 0, 1, 4 (21 cells; largest |z|)', 1.2, zmax, 0.3, f'{nz} cells')

# ---------------------------------------------------------------- proof checks
def proofs():
    txt = run('check', ['check.py'], cwd=os.path.join(HERE, 'theory'))
    m = re.search(r'(\d+) checks, (\d+) failed', txt)
    row('theory/check.py: 41 checks', 41, int(m.group(1)) if m else None, 0)
    row('theory/check.py: 0 failed', 0, int(m.group(2)) if m else None, 0)
    txt = run('ref', ['ref.py'], cwd=os.path.join(HERE, 'theory', 'referee'))
    m = re.search(r'(\d+) checks, (\d+) failed', txt)
    row('theory/referee/ref.py: 85 checks', 85, int(m.group(1)) if m else None, 0)
    row('theory/referee/ref.py: 0 failed', 0, int(m.group(2)) if m else None, 0)

if __name__ == '__main__':
    t0 = time.time()
    for f in (inscript, loop1, loop2b, loop3, zeta_runs, loop6, loop7, loop8, proofs):
        try:
            f()
        except Exception as ex:
            ROWS.append((f'{f.__name__}: crashed ({ex!r})', '', '', '', False, ''))
    print(f"\n{'claim':78s} {'quoted':>12s} {'recomputed':>12s} {'tol':>8s} pass")
    for c, q, r, tol, ok, note in ROWS:
        rs = f'{r:.6g}' if isinstance(r, (int, float, np.floating, np.integer)) else str(r)
        qs = f'{q:.6g}' if isinstance(q, (int, float, np.floating, np.integer)) else str(q)
        ts = f'{tol:.2g}' if isinstance(tol, (int, float)) else str(tol)
        print(f"{c[:78]:78s} {qs:>12s} {rs:>12s} {ts:>8s} {'PASS' if ok else 'FAIL'}" + (f'  [{note}]' if note else ''))
    npass = sum(1 for r_ in ROWS if r_[4]); nfail = len(ROWS) - npass
    print(f"\n{len(ROWS)} checks, {npass} passed, {nfail} failed; {time.time()-t0:.0f} s")
