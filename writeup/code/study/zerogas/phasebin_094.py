"""Round 147's 0.94: is the base independent of p's wave?  A phase-resolved, null-controlled test on the real zeros.

For every L-function L(s, chi_D) of a test set and prime p, each unfolded nearest-neighbour spacing s gets the phase
psi of p's explicit-formula wave at its midpoint height t:  psi = t ln p + pi (1 - chi_D(p))/2, local density of the
wave rho(psi) = 1 - (k/pi) Re(z/(1-z)), z = p^(-1/2) e^(i psi), k = 2 pi ln p / L(t), L = ln(|D| t / 2 pi).
  DATA  (p not| D): the real with-p zeros; the closure says s = s_base / rho (dilation) with s_base independent of psi,
        so per phase bin: mean(s) follows 1/rho and the variance of rho*s is flat in psi.
  SURR  (p | D): the closure's own prediction on the real base: the review's ADD surrogate, x solves x + dN_p(x) = y
        with y the real (missing-p) zeros and a random phase; same binning with the surrogate's phase.
  NULL  (p | D): the real missing-p zeros binned by the same formula with chi = 1 (there is no wave): every bin flat.
Per bin: count, mean s, var s, var(rho s).  Totals: Var(s) split into within-bin and between-bin parts, DATA vs SURR.
Usage: phasebin_094.py SET p [nbins] [nphase]      (SET in B, Dn, Fn, C, Bp)"""
import os, sys, math, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LZ = os.path.join(HERE, '..', '..', '..', 'data', 'riemann', 'lzeros') + '/'
SETS = {'B': (['r134_B.npz'], 100, 600), 'Dn': (['r136_Dn.npz'], 100, 600), 'Fn': (['r138_Fn.npz'], 100, 600),
        'C': (['r134_C.npz'], 600, 1000), 'Bp': (['r138_Bp.npz'], 600, 1000)}

def kron(D, p):
    if D % p == 0: return 0
    if p == 2: return 1 if D % 8 in (1, 7) else -1
    return 1 if pow(D % p, (p - 1) // 2, p) == 1 else -1
def unfold(t, q): return t / (2 * math.pi) * np.log(q * t / (2 * math.pi * math.e))
def tinv(x, q, t0):
    t = t0.copy()
    for _ in range(8): t = t + (x - unfold(t, q)) * 2 * math.pi / np.log(q * t / (2 * math.pi))
    return t
def wave(t, p, c, ph): return np.angle(1 - c * p ** -0.5 * np.exp(1j * (t * math.log(p) + ph))) / math.pi
def add_wave(t, q, p, ph):
    """surrogate with-p positions x (unfolded) and their heights, from real missing-p zeros t: x + dN_p(x) = y"""
    y = unfold(t, q); x = y.copy(); tt = t.copy()
    for _ in range(60):
        tt = tinv(x, q, tt); xn = y - wave(tt, p, 1, ph)
        if np.max(abs(xn - x)) < 1e-12: x = xn; break
        x = xn
    return x, tinv(x, q, tt)
def rho_of(t, q, p, ph):
    L = np.log(q * t / (2 * math.pi)); k = 2 * math.pi * math.log(p) / L
    z = p ** -0.5 * np.exp(1j * (t * math.log(p) + ph))
    return 1 - (k / math.pi) * np.real(z / (1 - z))
def psi_of(t, p, ph): return np.mod(t * math.log(p) + ph, 2 * math.pi)

def accumulate(acc, x, th, q, p, ph, nb):
    s = np.diff(x); tm = 0.5 * (th[1:] + th[:-1]); psi = psi_of(tm, p, ph); rho = rho_of(tm, q, p, ph)
    b = np.minimum((psi / (2 * math.pi) * nb).astype(int), nb - 1)
    for j in range(nb):
        m = b == j; acc['n'][j] += m.sum(); acc['s1'][j] += s[m].sum(); acc['s2'][j] += (s[m] ** 2).sum()
        acc['r1'][j] += (rho[m] * s[m]).sum(); acc['r2'][j] += ((rho[m] * s[m]) ** 2).sum(); acc['rho'][j] += rho[m].sum()

def report(name, acc, nb):
    n = acc['n']; ms = acc['s1'] / n; vs = acc['s2'] / n - ms ** 2; mr = acc['r1'] / n; vr = acc['r2'] / n - mr ** 2
    N = n.sum(); mall = acc['s1'].sum() / N; vall = acc['s2'].sum() / N - mall ** 2
    within = (n * vs).sum() / N; between = (n * (ms - mall) ** 2).sum() / N
    print('%-5s spacings %d  Var(s) %.5f = within %.5f + between %.5f ; mean rho*s %.4f var(rho*s) %.5f'
          % (name, N, vall, within, between, acc['r1'].sum() / N, (acc['r2'].sum() / N - (acc['r1'].sum() / N) ** 2)))
    print('      bin  <rho>   <s>    1/<rho>  var(s)   var(rho s)   n')
    for j in range(nb):
        print('      %2d  %.4f  %.4f  %.4f  %.5f  %.5f  %6d' % (j, acc['rho'][j] / n[j], ms[j], 1 / (acc['rho'][j] / n[j]), vs[j], vr[j], n[j]))
    return dict(N=int(N), var=vall, within=within, between=between, ms=ms.tolist(), vs=vs.tolist(), vr=vr.tolist(), n=n.tolist())

def main():
    name = sys.argv[1]; p = int(sys.argv[2]); nb = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    nph = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    files, lo, hi = SETS[name]; Z = {}
    for f in files:
        z = np.load(LZ + f); Z.update({int(k[1:]): np.sort(np.array(z[k])) for k in z.files})
    new = lambda: {k: np.zeros(nb) for k in ('n', 's1', 's2', 'r1', 'r2', 'rho')}
    A = {'DATA': new(), 'SURR': new(), 'NULL': new(), 'BASE': new()}
    rng = np.random.default_rng(94); nd = ns = 0
    for D, g in Z.items():
        q = abs(D); t = g[(g >= lo) & (g <= hi)]; c = kron(D, p)
        if c != 0:
            ph = 0.0 if c == 1 else math.pi
            accumulate(A['DATA'], unfold(t, q), t, q, p, ph, nb); nd += 1
        else:
            off = rng.uniform(0, 2 * math.pi)
            for j in range(nph):
                ph = off + 2 * math.pi * j / nph
                x, th = add_wave(t, q, p, ph); accumulate(A['SURR'], x, th, q, p, ph, nb)
                accumulate(A['NULL'], unfold(t, q), t, q, p, ph, nb)     # no wave in these zeros: flat expected
            ns += 1
    print('set %s p %d: %d L-functions with p good (DATA), %d with p | D (SURR with %d phases, NULL)' % (name, p, nd, ns, nph))
    out = {k: report(k, A[k], nb) for k in ('DATA', 'SURR', 'NULL')}
    d, s = out['DATA'], out['SURR']
    print('DATA - SURR: Var %.5f  within %.5f  between %.5f' % (d['var'] - s['var'], d['within'] - s['within'], d['between'] - s['between']))
    json.dump(out, open(os.path.join(HERE, 'phasebin_%s_p%d.json' % (name, p)), 'w'))

if __name__ == '__main__':
    main()
