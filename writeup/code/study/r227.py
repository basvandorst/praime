#!/usr/bin/env python3
"""Round 227: the explicit formula as an inverse problem (zeros -> conductor, rank, coefficients).

Usage:
  python3 r227.py validate   <scratch>   known objects (zeta, 11a, 37a, chi_-4, a complex character mod 5,
                                         the weight-16 form of level 1); allowed before registration
  python3 r227.py blind-make <scratch>   AFTER the registration commit: zero lists obj*.txt (seeded shuffle),
                                         control lists ctrl*.txt, key in <scratch>/key/key.json
  python3 r227.py rec-all    <scratch>   runs r227_rec.py (no PARI, no key) on every list
  python3 r227.py score      <scratch>   compares with the key, rules R1-R5, writes writeup/data/study/r227_score.json

Zeros of the known objects: zeta from writeup/data/riemann/zeros_40000_flint.txt, 11a and 37a from the cache
named in ZCACHE (PARI lfunzeros, round 220/225), the others by PARI here.
Conventions: analytic normalisation; Lambda_f(p) = a_p ln p / sqrt(p) with a_p the integer trace (weight 2).
"""
import sys, os, json, math, time, subprocess, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
import r227_rec as R

ZETA = os.path.join(REPO, 'writeup/data/riemann/zeros_40000_flint.txt')
ZCACHE = '/home/bas/.claude/jobs/984f6317/tmp/r225'
OUT = os.path.join(REPO, 'writeup/data/study')
SEED = 227227
T_BLIND = 300
T_HIGH = 1000
CURVES = {'14a1': '[1,0,1,4,-6]', '15a1': '[1,1,1,-10,-10]', '17a1': '[1,-1,1,-1,-14]', '19a1': '[0,1,1,-9,-15]',
          '26a1': '[1,0,1,-5,-8]', '26b1': '[1,-1,1,-3,3]', '43a1': '[0,1,1,0,0]', '53a1': '[1,-1,1,0,0]',
          '389a1': '[0,1,1,-2,0]'}
CURVE_N = {'14a1': 14, '15a1': 15, '17a1': 17, '19a1': 19, '26a1': 26, '26b1': 26, '43a1': 43, '53a1': 53, '389a1': 389}
CURVE_RANK = {'14a1': 0, '15a1': 0, '17a1': 0, '19a1': 0, '26a1': 0, '26b1': 0, '43a1': 1, '53a1': 1, '389a1': 2}
HIGH = ['14a1', '15a1']                       # also to height T_HIGH
REAL_D = [-23, -20, -19, -15, -11, -8, -7, 8, 12, 13, 17, 21, 24, 28, 29]
CPLX_Q = [7, 11, 13, 17, 19, 23]
PMAX_KEY = 20000
T_GRID = [150, 170, 190, 210, 230, 250, 275, 300]       # R4, error against T
N_BINS = [(2, 3), (4, 5), (6, 8), (9, 12), (13, 17), (18, 24), (25, 32), (33, 40)]   # R4, error against n


def get_pari():
    import cypari2
    pari = cypari2.Pari(); pari.allocatemem(200 * 10 ** 6)
    return pari


def write_list(path, T, zeros):
    with open(path, 'w') as f:
        f.write(f'# T {T}\n')
        for v in zeros:
            f.write(repr(float(v)) + '\n')


def pvec(pari, expr):
    return [int(v) for v in str(pari(expr))[1:-1].split(',')]


def curve_truth(pari, coef, pmax):
    pari(f'E=ellinit({coef})')
    N = int(pari('ellglobalred(E)[1]'))
    ps = pvec(pari, f'primes([2,{pmax}])')
    ap = pvec(pari, f'apply(p->ellap(E,p),primes([2,{pmax}]))')
    return N, dict(zip(ps, ap))


def curve_zeros(pari, coef, T):
    pari(f'E=ellinit({coef})'); pari('L=lfuncreate(E)')
    z = np.array([float(v) for v in pari(f'lfunzeros(L,{T})')])
    return z


def char_zeros(pari, q, a, T):
    """All zeros (signed) of L(s, chi) for the Conrey character chi_q(a, .)."""
    zp = [float(v) for v in pari(f'lfunzeros(lfuncreate(Mod({a},{q})),{T})')]
    ainv = pow(a, -1, q)
    zm = [-float(v) for v in pari(f'lfunzeros(lfuncreate(Mod({ainv},{q})),{T})')]
    return np.array(sorted(zm + zp))


def char_values(pari, q, a, pmax):
    pari(f'G=znstar({q},1)'); pari(f'c=znconreylog(G,{a})')
    out = {}
    for p in pvec(pari, f'primes([2,{pmax}])'):
        if q % p == 0:
            out[p] = [0.0, 0.0]
        else:
            e = pari(f'chareval(G,c,{p})')
            e = float(e)
            out[p] = [math.cos(2 * PI * e), math.sin(2 * PI * e)]
    return out


PI = math.pi


def lam_truth(obj, n, p, k):
    """Lambda_f(n) (complex) for n = p^k from the key entry."""
    lp = math.log(p)
    if obj['kind'] == 'curve' or obj['kind'] == 'form':
        w = obj['weight']; a = obj['ap'][str(p)] / p ** ((w - 1) / 2)
        if obj['N'] % p == 0:
            return a ** k * lp
        t0, t1 = 2.0, a
        for _ in range(k - 1):
            t0, t1 = t1, a * t1 - t0
        return t1 * lp
    v = complex(*obj['ap'][str(p)])
    return v ** k * lp


def compare(rec, obj):
    """Counts and errors of one reconstruction against its truth."""
    claims = rec['claims']; wrong = []
    for ps, c in claims.items():
        t = obj['ap'][ps]
        if obj['kind'] in ('curve', 'form'):
            if int(c['value']) != int(t):
                wrong.append(int(ps))
        else:
            if abs(complex(*c['value']) - complex(*t)) > 1e-6:
                wrong.append(int(ps))
    zs = []; zsinf = []
    for e in rec['lam']:
        if str(e['p']) not in obj['ap']:
            continue                                   # key of the weight-12 form stops at p = 3000
        t = lam_truth(obj, e['n'], e['p'], e['k'])
        est = complex(*e['first'])
        prior = math.log(e['p']) * (1.0 if e['k'] == 1 else 1.5)
        for part in ((est.real - t.real),) + (((est.imag - t.imag),) if rec['signed'] else ()):
            z = part / e['first_sd']
            zs.append(z)
            if e['first_sd'] < 0.5 * prior:
                zsinf.append(z)
    cls_true = obj['cls']
    ok_struct = (rec['cls'] == cls_true and rec['conductor'] == obj['N'] and abs(rec['conductor_est'] - obj['N']) < 0.1
                 and rec['central_order'] == obj['rank'])
    return dict(ok_struct=bool(ok_struct), n_claimed=len(claims), wrong=wrong, P_rec=rec['P_rec'],
                chi2_all=float(np.mean(np.square(zs))), n_all=len(zs),
                chi2_inf=float(np.mean(np.square(zsinf))) if zsinf else None, n_inf=len(zsinf),
                sum_z2_inf=float(np.sum(np.square(zsinf))), max_z_inf=float(np.max(np.abs(zsinf))) if zsinf else None)


def corner_errors(path, obj, cls, lnQ, Tcut, nmax=40):
    """Raw errors of the corner route and of the linear route, and the predicted first-order error R Lambda."""
    L = R.load_list(path, Tcut)
    cr = R.corner_route(L, cls, lnQ, nmax); lr = R.linear_route(L, cls, nmax)
    nfull = cr['Rfull'].shape[0] + 1                     # the matrix runs over n = 2 .. nfull
    pp = {m: (p, k) for m, p, k in R.prime_powers(nfull)}
    lamf = np.array([lam_truth(obj, n, *pp[n]).real if n in pp else 0.0 for n in range(2, nfull + 1)])
    lam = lamf[:len(cr['n'])]
    return dict(n=cr['n'], lam=lam, raw_err=cr['raw'] - lam, pred=(cr['Rfull'] @ lamf)[:len(lam)],
                corr_err=cr['corrected'] - lam, lin_err=lr['raw'] - lam)


def slope(x, y):
    x = np.log(np.asarray(x, float)); y = np.log(np.asarray(y, float))
    A = np.stack([x, np.ones_like(x)], axis=1)
    co, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
    return float(co[0])


def law_fits(items):
    """items: list of (path, obj, cls, lnQ). RMS of the raw corner error over objects: against n at T = 300
    (8 bins) and against T at n = 2..12 (8 heights). Returns the exponents and the regression on the prediction."""
    perT = {}
    for T in T_GRID:
        perT[T] = [corner_errors(p, o, c, q, T) for p, o, c, q in items]
    E = perT[T_GRID[-1]]
    ns = E[0]['n']
    xs = []; ys = []; ysc = []; ysl = []; yp = []
    for lo, hi in N_BINS:
        sel = (ns >= lo) & (ns <= hi)
        xs.append(math.sqrt(lo * hi))
        ys.append(math.sqrt(np.mean([np.mean(e['raw_err'][sel] ** 2) for e in E])))
        yp.append(math.sqrt(np.mean([np.mean(e['pred'][sel] ** 2) for e in E])))
        ysc.append(math.sqrt(np.mean([np.mean(e['corr_err'][sel] ** 2) for e in E])))
        ysl.append(math.sqrt(np.mean([np.mean(e['lin_err'][sel] ** 2) for e in E])))
    sel = (ns >= 2) & (ns <= 12)
    yt = [math.sqrt(np.mean([np.mean(e['raw_err'][sel] ** 2) for e in perT[T]])) for T in T_GRID]
    ytp = [math.sqrt(np.mean([np.mean(e['pred'][sel] ** 2) for e in perT[T]])) for T in T_GRID]
    ytl = [math.sqrt(np.mean([np.mean(e['lin_err'][sel] ** 2) for e in perT[T]])) for T in T_GRID]
    ytc = [math.sqrt(np.mean([np.mean(e['corr_err'][sel] ** 2) for e in perT[T]])) for T in T_GRID]
    # regression of the actual raw error on the predicted one, all objects, n = 2..40, T = 300
    a = np.concatenate([e['raw_err'] for e in E]); b = np.concatenate([e['pred'] for e in E])
    reg = float(a @ b / (b @ b)); corr = float(a @ b / math.sqrt((a @ a) * (b @ b)))
    return dict(n_bins=xs, rms_raw_n=ys, rms_pred_n=yp, rms_corr_n=ysc, rms_lin_n=ysl,
                a_raw=slope(xs, ys), a_pred=slope(xs, yp), a_lin=slope(xs, ysl),
                T_grid=T_GRID, rms_raw_T=yt, rms_pred_T=ytp, rms_lin_T=ytl, rms_corr_T=ytc,
                b_raw=-slope(T_GRID, yt), b_pred=-slope(T_GRID, ytp), b_lin=-slope(T_GRID, ytl),
                reg_slope=reg, reg_corr=corr)


# ---------------------------------------------------------------- validate
def validate(scr):
    pari = get_pari()
    os.makedirs(scr, exist_ok=True)
    checks = []; res = {}

    def chk(name, ok, val=''):
        checks.append((name, bool(ok))); print(('ok   ' if ok else 'FAIL ') + name, val, flush=True)
    objs = {}
    z = np.loadtxt(ZETA)
    chk('first zero of zeta 14.134725', abs(z[0] - 14.134725) < 1e-6, z[0])
    write_list(f'{scr}/val_zeta.txt', 1000, z[z <= 1000])
    ps = pvec(pari, f'primes([2,{PMAX_KEY}])')
    objs['zeta'] = dict(kind='char', N=1, rank=0, cls=['zeta', 0], ap={str(p): [1.0, 0.0] for p in ps}, file='val_zeta.txt')
    for nm, coef, N, rk, z1, aps in (('11a', '[0,-1,1,-10,-20]', 11, 0, 6.36261389, [-2, -1, 1, -2, 1, 4]),
                                     ('37a', '[0,0,1,-1,0]', 37, 1, 5.00317001, [-2, -3, -2, -1, -5, -2])):
        zz = np.load(f'{ZCACHE}/zeros_{nm}.npy')
        Nn, ap = curve_truth(pari, coef, PMAX_KEY)
        chk(f'{nm}: conductor', Nn == N); chk(f'{nm}: first zero {z1}', abs(zz[zz > 0][0] - z1) < 2e-8)
        chk(f'{nm}: a_p list', [ap[p] for p in (2, 3, 5, 7, 11, 13)] == aps)
        Tm = 1000 if nm == '11a' else 999.9
        write_list(f'{scr}/val_{nm}.txt', Tm, zz[zz <= Tm])
        objs[nm] = dict(kind='curve', N=N, rank=rk, weight=2, cls=['d2', 2], ap={str(p): a for p, a in ap.items()},
                        file=f'val_{nm}.txt')
    # chi_-4 (odd, q = 4) and the complex character chi_5(2, .) (odd, q = 5)
    zz = np.array([float(v) for v in pari('lfunzeros(lfuncreate(-4),300)')])
    write_list(f'{scr}/val_chi4.txt', 300, zz)
    objs['chi4'] = dict(kind='char', N=4, rank=0, cls=['d1', 1], file='val_chi4.txt',
                        ap={str(p): [float(int(pari(f'kronecker(-4,{p})'))), 0.0] for p in ps})
    zz = char_zeros(pari, 5, 2, 300)
    write_list(f'{scr}/val_chi5c.txt', 300, zz)
    objs['chi5c'] = dict(kind='char', N=5, rank=0, cls=['d1', 1], file='val_chi5c.txt', ap={str(p): v for p, v in char_values(pari, 5, 2, PMAX_KEY).items()})
    zz = char_zeros(pari, 29, 2, 300)
    write_list(f'{scr}/val_chi29c.txt', 300, zz)
    objs['chi29c'] = dict(kind='char', N=29, rank=0, cls=['d1', 1], file='val_chi29c.txt', ap={str(p): v for p, v in char_values(pari, 29, 2, PMAX_KEY).items()})
    # weight 16, level 1
    try:
        pari('mf=mfinit([1,16],0)'); pari('f16=mfbasis(mf)[1]'); pari('L16=lfunmf(mf,f16)')
        zz = np.array([float(v) for v in pari('lfunzeros(L16,300)')])
        write_list(f'{scr}/val_w16.txt', 300, zz)
        co = pvec(pari, 'mfcoefs(f16,100)')
        objs['w16'] = dict(kind='form', N=1, rank=0, weight=16, cls=['d2', 16], file='val_w16.txt',
                           ap={str(p): co[p] // co[1] for p in ps if p <= 100})
    except Exception as e:
        print('weight-16 form not available:', e)
    json.dump(objs, open(f'{scr}/val_key.json', 'w'))
    items = []
    for nm, o in objs.items():
        for T in ((300, 1000) if nm == '11a' else (300,)):
            t0 = time.time()
            rec = R.reconstruct(f'{scr}/{o["file"]}', T)
            if o['kind'] == 'form':
                rec['lam'] = [e for e in rec['lam'] if e['p'] <= 100]
                rec['claims'] = {p: c for p, c in rec['claims'].items() if int(p) <= 100}
            cmp_ = compare(rec, o)
            res[f'{nm}@{T}'] = dict(cls=rec['cls'], N_est=rec['conductor_est'], structure_rms=rec['structure'][0]['rms'],
                                    second_rms=rec['structure'][1]['rms'], counting=rec['counting_fit'], lnQ_K=rec['lnQ_from_K'],
                                    eta=rec['eta_first'], res_first=rec['res_first'], flags=rec['flags'], zeros=rec['n_zeros'], **cmp_)
            print(f'{nm} T={T}: class {rec["cls"]} N_est {rec["conductor_est"]:.8f} rms {rec["structure"][0]["rms"]:.1e} '
                  f'(next {rec["structure"][1]["rms"]:.1e}) count-fit d {rec["counting_fit"]["d_free"]:.4f} lnQ {rec["counting_fit"]["lnQ"]:.5f} '
                  f'c0 {rec["counting_fit"]["c0"]:.3f} lnQ_K {rec["lnQ_from_K"]} | zeros {rec["n_zeros"]} claimed {cmp_["n_claimed"]} wrong {cmp_["wrong"]} '
                  f'P_rec {cmp_["P_rec"]} chi2_inf {cmp_["chi2_inf"]} (n {cmp_["n_inf"]}, max {cmp_["max_z_inf"]}) chi2_all {cmp_["chi2_all"]:.3f} '
                  f'eta {rec["eta_first"]:.1e} res {rec["res_first"]:.1e} flags {rec["flags"]} [{time.time() - t0:.0f} s]', flush=True)
            chk(f'{nm}@{T}: class, conductor, central order', cmp_['ok_struct'])
            chk(f'{nm}@{T}: no wrong claim', not cmp_['wrong'])
            chk(f'{nm}@{T}: not flagged', not rec['flags'])
            if T == 300 and o['kind'] != 'form' and nm != 'chi29c':
                items.append((f'{scr}/{o["file"]}', o, tuple(rec['cls']), math.log(rec['conductor'])))
    # controls on known objects: the consistency checks must flag them
    z11 = np.load(f'{ZCACHE}/zeros_11a.npy'); z11 = z11[z11 <= 300]; z37 = np.load(f'{ZCACHE}/zeros_37a.npy'); z37 = z37[z37 <= 300]
    ctr = {'11a minus zero 10': np.delete(z11, 9), '11a minus zero nearest T/2': np.delete(z11, np.argmin(np.abs(z11 - 150))),
           '11a minus zero nearest 0.95 T': np.delete(z11, np.argmin(np.abs(z11 - 285))),
           '11a and 37a merged': np.sort(np.concatenate([z11, z37])),
           '11a, zero 10 moved by 1e-4': np.concatenate([z11[:9], [z11[9] + 1e-4], z11[10:]])}
    for nm, zz in ctr.items():
        write_list(f'{scr}/val_ctrl.txt', 300, zz)
        try:
            rec = R.reconstruct(f'{scr}/val_ctrl.txt', 300)
            fl = rec['flags']; info = f'class {rec["cls"]} N_est {rec["conductor_est"]:.5f} rms {rec["structure"][0]["rms"]:.1e} claimed {rec["n_claimed"]}'
        except SystemExit as e:
            fl = [str(e)]; info = ''
        res['control ' + nm] = dict(flags=fl[:4], info=info)
        print(f'control [{nm}]: flagged {bool(fl)} {info} {fl[:2]}', flush=True)
        if '0.95' not in nm:
            chk(f'control {nm}: flagged', bool(fl))
    # the corner (variance) route and the linear route on the known objects
    for nm, sub in (('zeta', [i for i in items if i[1]['file'] == 'val_zeta.txt']),
                    ('curves', [i for i in items if i[1]['kind'] == 'curve']), ('all', items)):
        lf = law_fits(sub)
        res['law_' + nm] = lf
        print(f'law [{nm}]: a_raw {lf["a_raw"]:.2f} (pred {lf["a_pred"]:.2f}) b_raw {lf["b_raw"]:.2f} (pred {lf["b_pred"]:.2f}) '
              f'reg {lf["reg_slope"]:.3f} corr {lf["reg_corr"]:.3f} a_lin {lf["a_lin"]:.2f} b_lin {lf["b_lin"]:.2f}')
        print('   n bins', [round(v, 1) for v in lf['n_bins']]); print('   rms raw ', ['%.2e' % v for v in lf['rms_raw_n']])
        print('   rms pred', ['%.2e' % v for v in lf['rms_pred_n']]); print('   rms corr', ['%.2e' % v for v in lf['rms_corr_n']])
        print('   rms lin ', ['%.2e' % v for v in lf['rms_lin_n']])
        print('   T', lf['T_grid']); print('   rms raw ', ['%.2e' % v for v in lf['rms_raw_T']]); print('   rms corr', ['%.2e' % v for v in lf['rms_corr_T']])
        print('   rms lin ', ['%.2e' % v for v in lf['rms_lin_T']])
    e = corner_errors(f'{scr}/val_zeta.txt', objs['zeta'], ('zeta', 0), 0.0, 300, 12)
    chk('zeta: corner route, raw error = predicted R Lambda to 0.003, n <= 12', np.max(np.abs(e['raw_err'] - e['pred'])) < 0.003)
    print('zeta corner route, T = 300: n, Lambda, raw, predicted error, corrected error, linear error')
    for i in range(len(e['n'])):
        print(f'   {e["n"][i]:3d} {e["lam"][i]:8.5f} {e["raw_err"][i]:+.5f} {e["pred"][i]:+.5f} {e["corr_err"][i]:+.6f} {e["lin_err"][i]:+.5f}')
    chk('zeta: Lambda(n) = ln p from the corner route (corrected) to 0.003, n <= 12', np.max(np.abs(e['corr_err'])) < 0.003)
    nfail = sum(1 for _, ok in checks if not ok)
    res['checks'] = checks
    json.dump(res, open(os.path.join(OUT, 'r227_validate.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print(f'{len(checks) - nfail} of {len(checks)} checks pass'); print('PASS' if nfail == 0 else 'FAIL')
    sys.exit(0 if nfail == 0 else 1)


# ---------------------------------------------------------------- blind-make
def blind_make(scr):
    reg = os.path.join(OUT, 'preregister', 'round227.txt')
    if subprocess.run(['git', '-C', REPO, 'ls-files', '--error-unmatch', reg], capture_output=True).returncode != 0:
        raise SystemExit('registration file is not committed: blind-make refused')
    bd = f'{scr}/blind'; kd = f'{scr}/key'
    if os.path.exists(bd):
        raise SystemExit('blind directory exists: blind-make runs once')
    os.makedirs(bd); os.makedirs(kd)
    pari = get_pari(); rng = random.Random(SEED)
    D = rng.choice(REAL_D); q = rng.choice(CPLX_Q)
    a = rng.choice([v for v in range(2, q - 1)])
    lists = []                                            # (label, T, zeros, key entry)
    ps = pvec(pari, f'primes([2,{PMAX_KEY}])')
    seen = {}
    for lab, coef in CURVES.items():
        t0 = time.time()
        N, ap = curve_truth(pari, coef, PMAX_KEY)
        assert N == CURVE_N[lab], f'conductor of {lab}'
        pari('L=lfuncreate(E)')
        rk = int(pari('lfunorderzero(L)'))
        assert rk == CURVE_RANK[lab], f'rank of {lab}'
        Tm = T_HIGH if lab in HIGH else T_BLIND
        z = np.array([float(v) for v in pari(f'lfunzeros(L,{Tm})')])
        z = np.concatenate([np.zeros(rk), z[z > 1e-9]])
        sig = tuple(ap[p] for p in ps[:30])
        assert sig not in seen.values(), 'two curves with the same coefficients'
        seen[lab] = sig
        key = dict(label=lab, kind='curve', N=N, rank=rk, weight=2, cls=['d2', 2], ap={str(p): v for p, v in ap.items()})
        lists.append((lab, T_BLIND, z[z <= T_BLIND], key))
        if lab in HIGH:
            lists.append((lab, T_HIGH, z, key))
        print(f'curve made, {len(z)} zeros, {time.time() - t0:.0f} s', flush=True)
    z = np.array([float(v) for v in pari(f'lfunzeros(lfuncreate({D}),{T_BLIND})')])
    key = dict(label=f'kronecker({D},.)', kind='char', N=abs(D), rank=0, cls=['d1', 1 if D < 0 else 0],
               ap={str(p): [float(int(pari(f'kronecker({D},{p})'))), 0.0] for p in ps})
    lists.append((key['label'], T_BLIND, z, key))
    z = char_zeros(pari, q, a, T_BLIND)
    odd = int(pari(f'zncharisodd(znstar({q},1),znconreylog(znstar({q},1),{a}))'))
    key = dict(label=f'conrey chi_{q}({a},.)', kind='char', N=q, rank=0, cls=['d1', odd], ap={str(p): v for p, v in char_values(pari, q, a, PMAX_KEY).items()})
    lists.append((key['label'], T_BLIND, z, key))
    z = np.array([float(v) for v in pari(f'lfunzeros(lfunetaquo([1,24]),{T_BLIND})')])
    key = dict(label='Delta', kind='form', N=1, rank=0, weight=12, cls=['d2', 12],
               ap={str(p): int(pari(f'ramanujantau({p})')) for p in ps if p <= 3000})
    lists.append(('Delta', T_BLIND, z, key))
    rng.shuffle(lists)
    keyall = {}
    for i, (lab, T, z, key) in enumerate(lists):
        nm = f'obj{i + 1:02d}.txt'
        write_list(f'{bd}/{nm}', T, z); keyall[nm] = dict(T=T, **key)
    # controls from the first two curve lists at T_BLIND in the shuffled order
    cur = [(lab, z) for lab, T, z, key in lists if key['kind'] == 'curve' and T == T_BLIND]
    zb = cur[0][1]; zp = zb[zb > 0]; z2 = cur[1][1]
    def without(v):
        i = int(np.argmin(np.abs(zb - v))); return np.delete(zb, i)
    ctr = [('one zero removed: the 10th positive zero', without(zp[9]), True),
           ('one zero removed: nearest T/2', without(T_BLIND / 2), True),
           ('two curves merged', np.sort(np.concatenate([zb, z2])), True),
           ('one zero removed: nearest 0.95 T (reported, not a rule)', without(0.95 * T_BLIND), False),
           ('10th positive zero moved by 1e-4 (reported, not a rule)', np.sort(np.concatenate([without(zp[9]), [zp[9] + 1e-4]])), False)]
    for i, (desc, z, rule) in enumerate(ctr):
        nm = f'ctrl{i + 1}.txt'
        write_list(f'{bd}/{nm}', T_BLIND, z)
        keyall[nm] = dict(control=desc, rule=rule, base=cur[0][0], second=cur[1][0])
    json.dump(keyall, open(f'{kd}/key.json', 'w'))
    print(f'{len(lists)} blind lists and {len(ctr)} controls written; key in {kd}/key.json')


# ---------------------------------------------------------------- rec-all
def rec_all(scr):
    bd = f'{scr}/blind'; rd = f'{scr}/rec'
    os.makedirs(rd, exist_ok=True)
    for nm in sorted(os.listdir(bd)):
        t0 = time.time()
        out = f'{rd}/{nm[:-4]}.json'
        pr = subprocess.run([sys.executable, os.path.join(HERE, 'r227_rec.py'), 'rec', f'{bd}/{nm}', out],
                            capture_output=True, text=True)
        if pr.returncode != 0:
            json.dump(dict(file=nm, failed=True, aborted=True, flags=['reconstruction aborted: ' + (pr.stderr.strip().splitlines() or ['?'])[-1]]),
                      open(out, 'w'))
            print(f'{nm}: aborted: {(pr.stderr.strip().splitlines() or ["?"])[-1]}', flush=True)
        else:
            print(pr.stdout.strip()[:400], f'[{time.time() - t0:.0f} s]', flush=True)


# ---------------------------------------------------------------- score
PRED = {('curve', 300): 172, ('curve', 1000): 389, ('real', 300): 301, ('complex', 300): 205, ('form', 300): 8}
FRAC = {'curve': 0.8, 'real': 0.8, 'complex': 0.8, 'form': 0.625}


def score(scr):
    key = json.load(open(f'{scr}/key/key.json'))
    rows = []; ctrl = []; z2 = 0.0; nz = 0; zmax = 0.0; items = []
    for nm in sorted(key):
        k = key[nm]; rec = json.load(open(f'{scr}/rec/{nm[:-4]}.json'))
        if 'control' in k:
            ctrl.append(dict(file=nm, control=k['control'], rule=k['rule'], flagged=bool(rec['failed']), flags=rec['flags'][:3],
                             n_claimed=rec.get('n_claimed')))
            continue
        if rec.get('aborted'):
            rows.append(dict(file=nm, label=k['label'], T=k['T'], ok_struct=False, aborted=True, flagged=True, n_claimed=0, wrong=[],
                             need=0, kind=k['kind'])); continue
        c = compare(rec, k)
        kind = k['kind'] if k['kind'] != 'char' else ('complex' if rec['signed'] else 'real')
        pred = PRED[(kind, int(k['T']))]
        need = math.ceil(FRAC[kind] * pred)
        rows.append(dict(file=nm, label=k['label'], T=k['T'], kind=kind, zeros=rec['n_zeros'], N_true=k['N'], N_est=rec['conductor_est'],
                         cls_true=k['cls'], cls_rec=rec['cls'], rank_true=k['rank'], rank_rec=rec['central_order'],
                         structure_rms=rec['structure'][0]['rms'], next_rms=rec['structure'][1]['rms'],
                         d_count=rec['counting_fit']['d_free'], lnQ_count=rec['counting_fit']['lnQ'], lnQ_K=rec['lnQ_from_K'],
                         flagged=bool(rec['failed']), flags=rec['flags'][:3], predicted=pred, need=need, eta=rec['eta_first'], **c))
        z2 += c['sum_z2_inf']; nz += c['n_inf']; zmax = max(zmax, c['max_z_inf'] or 0)
        if k['kind'] == 'curve' and int(k['T']) == T_BLIND:
            items.append((f'{scr}/blind/{nm}', k, tuple(rec['cls']), math.log(max(rec['conductor'], 1))))
    print('file   label                T    zeros  N true/est           class true/rec       r t/r  claimed (need) wrong  P_rec  chi2_inf  flagged')
    for r in rows:
        if r.get('aborted'):
            print(r['file'], r['label'], 'ABORTED'); continue
        print(f"{r['file'][:5]}  {r['label']:<20s} {r['T']:<5d}{r['zeros']:<6d} {r['N_true']}/{r['N_est']:.7f}  {r['cls_true']}/{r['cls_rec']}  "
              f"{r['rank_true']}/{r['rank_rec']}  {r['n_claimed']} ({r['need']}) {len(r['wrong'])}  {r['P_rec']}  {r['chi2_inf']:.3f}  {r['flagged']} {r['flags']}")
    for c in ctrl:
        print(f"{c['file']}: {c['control']}: flagged {c['flagged']} claimed {c['n_claimed']} {c['flags'][:2]}")
    lf = law_fits(items)
    print(f'law (blind curves at T <= 300): a_raw {lf["a_raw"]:.3f} (model {lf["a_pred"]:.3f}), b_raw {lf["b_raw"]:.3f} (model {lf["b_pred"]:.3f}), '
          f'regression {lf["reg_slope"]:.4f}, correlation {lf["reg_corr"]:.4f}; linear route a {lf["a_lin"]:.3f} b {lf["b_lin"]:.3f}')
    for nm_ in ('n_bins', 'rms_raw_n', 'rms_pred_n', 'rms_corr_n', 'rms_lin_n', 'T_grid', 'rms_raw_T', 'rms_pred_T', 'rms_corr_T', 'rms_lin_T'):
        print('   ', nm_, ['%.3g' % v for v in lf[nm_]])
    chi2 = z2 / max(nz, 1)
    R1 = all(r['ok_struct'] for r in rows)
    R2 = all((not r['wrong']) and r['n_claimed'] >= r['need'] for r in rows)
    R3 = (0.15 <= chi2 <= 1.3) and zmax <= 4.5
    R4 = (0.7 <= lf['a_raw'] <= 1.5) and (0.8 <= lf['b_raw'] <= 1.25) and (0.9 <= lf['reg_slope'] <= 1.1) and lf['reg_corr'] >= 0.8
    R5 = all(c['flagged'] for c in ctrl if c['rule']) and not any(r['flagged'] for r in rows)
    c300 = [r['P_rec'] for r in rows if r['kind'] == 'curve' and r['T'] == T_BLIND]
    c1000 = [r['P_rec'] for r in rows if r['kind'] == 'curve' and r['T'] == T_HIGH]
    R2b = sum(1 for v in c300 if v == 1021) >= 7 and all(v == 2683 for v in c1000)
    print('R2b: P_rec of the curve lists at T = 300:', c300, 'at T = 1000:', c1000)
    rules = dict(R1=R1, R2=R2, R2b=R2b, R3=R3, R4=R4, R5=R5)
    print(f'R3: pooled chi2/dof {chi2:.3f} over {nz} entries, max |z| {zmax:.2f}')
    for k_, v in rules.items():
        print(k_, 'PASS' if v else 'FAIL')
    json.dump(dict(rows=rows, controls=ctrl, law=lf, chi2_pooled=chi2, n_chi2=nz, max_z=zmax, rules=rules),
              open(os.path.join(OUT, 'r227_score.json'), 'w'), indent=1)
    sys.exit(0 if all(rules.values()) else 1)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('validate', 'blind-make', 'rec-all', 'score'):
        sys.stderr.write(__doc__); sys.exit(2)
    mode, scr = sys.argv[1], sys.argv[2]
    {'validate': validate, 'blind-make': blind_make, 'rec-all': rec_all, 'score': score}[mode](scr)
