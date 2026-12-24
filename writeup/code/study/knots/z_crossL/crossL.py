# Cross two-point function of (L(s,chi_D), L(s,chi_{-4D})) at form-factor time tau, per sign of D. Registered in PREDICTION.txt.
import math, time, json, sys, numpy as np, cypari2, gmpy2
SIG = 0.1; TH = 40.0; NPER = 60; xc = math.sqrt(450000.0 * 600000.0)
TAUS = [0.25, 0.5, 0.65, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 1.75, 2.0]
pari = cypari2.Pari(); pari.allocatemem(400_000_000); rng = np.random.default_rng(5)
KMAX = int(1.1 * xc) + 2; kall = np.arange(3, KMAX, 2); sf = np.ones(len(kall), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kall = kall[sf]; kall = kall[(kall >= 0.9 * xc) & (kall < 1.1 * xc)]
ks = {c: np.sort(rng.choice(kall[kall % 4 == c], NPER, replace=False)) for c in (1, 3)}
# sieve of primes up to xmax for exact window sums at tau <= 1.3
kmax = float(max(ks[1].max(), ks[3].max())); xmax = int(kmax ** 1.3 * math.exp(0.45)) + 1
sv = np.ones(xmax + 1, bool); sv[:2] = False
for q in range(2, math.isqrt(xmax) + 1):
    if sv[q]: sv[q * q::q] = False
primes = np.flatnonzero(sv).astype(np.int64); del sv
print('primes to', xmax, len(primes), flush=True)
lp = np.log(primes.astype(float)); chi4 = np.where(primes % 4 == 1, 1.0, np.where(primes % 4 == 3, -1.0, 0.0))
def wlog(u, u0): return np.exp(-0.5 * ((u - u0) / SIG) ** 2)
def pnt_P(u0):  # sum_p w^2 ~ int e^u w(e^u)^2 / u du
    u = np.linspace(u0 - 0.5, u0 + 0.5, 20001); return float(np.trapezoid(np.exp(u) * wlog(u, u0) ** 2 / u, u))
def G_of(z, u0):  # explicit-formula transform: int w(e^u)/u e^{u/2} e^{i gamma u} du, returns 2 Re
    u = np.linspace(u0 - 0.45, u0 + 0.45, 3001); du = u[1] - u[0]; base = wlog(u, u0) / u * np.exp(u / 2)
    return 2 * (base[None, :] * np.cos(np.outer(z, u))).sum(1) * du
rows = []; t0 = time.time()
for c in (1, 3):
    for k in ks[c]:
        k = int(k); D = k if c == 1 else -k; out = dict(k=k, cls=c, D=D)
        zs = {}
        for tag, DD in (('1', D), ('2', -4 * D)):
            zs[tag] = np.array([float(t) for t in pari('lfunzeros(lfuncreate(%d), %f)' % (DD, TH))])
        out['nz1'] = len(zs['1']); out['nz2'] = len(zs['2'])
        lk = math.log(k)
        # exact prime-side symbols once (needed at tau <= 1.3 windows): restrict to primes within the union of windows
        msk = (lp > 0.25 * lk - 0.5) & (lp < 1.3 * lk + 0.5)
        pw = primes[msk]; lpw = lp[msk]; c4 = chi4[msk]
        chi = np.fromiter((gmpy2.jacobi(D % int(p), int(p)) for p in pw), dtype=float, count=len(pw)) if False else None
        for tau in TAUS:
            u0 = tau * lk; key = '%g' % tau
            # prime powers C_i = sum_{j>=2} (1/j) sum_p chi_i(p^j) w(p^j)
            C = {'1': 0.0, '2': 0.0}
            for j in (2, 3, 4, 5):
                sel = np.abs(j * lp - u0) < 0.5
                if not sel.any(): continue
                pj = primes[sel]; wj = wlog(j * lp[sel], u0) / j
                for tag, DD in (('1', D), ('2', -4 * D)):
                    if j % 2 == 0: chij = np.array([1.0 if math.gcd(int(p), abs(DD)) == 1 else 0.0 for p in pj])
                    else: chij = np.array([float(gmpy2.kronecker(DD, int(p))) for p in pj])
                    C[tag] += float((chij * wj).sum())
            Z1 = float(G_of(zs['1'], u0).sum()); Z2 = float(G_of(zs['2'], u0).sum())
            out['Z1_' + key] = Z1; out['Z2_' + key] = Z2; out['C1_' + key] = C['1']; out['C2_' + key] = C['2']
            if tau <= 1.3:
                sel = np.abs(lpw - u0) < 0.45; pp = pw[sel]; ww = wlog(lpw[sel], u0)
                chi = np.array([float(gmpy2.kronecker(D, int(p))) for p in pp])
                out['A1x_' + key] = float((chi * ww).sum()); out['A2x_' + key] = float((chi * ww * c4[sel]).sum())
                out['S1x_' + key] = float((chi * ww)[c4[sel] > 0].sum()); out['S3x_' + key] = float((chi * ww)[c4[sel] < 0].sum())
                out['Pall_' + key] = float(((chi != 0) * ww ** 2).sum()); out['P13_' + key] = float(((chi != 0) * ww ** 2 * c4[sel]).sum())
                out['P1_' + key] = float(((chi != 0) * ww ** 2)[c4[sel] > 0].sum()); out['P3_' + key] = float(((chi != 0) * ww ** 2)[c4[sel] < 0].sum())
            else:
                out['Pall_' + key] = pnt_P(u0); out['P13_' + key] = 0.0
        rows.append(out)
    print('class %d done (%.0f s)' % (c, time.time() - t0), flush=True)
    json.dump(dict(xc=xc, SIG=SIG, TH=TH, TAUS=TAUS, rows=rows), open('crossL_rows.json', 'w'))
print('saved', flush=True)
