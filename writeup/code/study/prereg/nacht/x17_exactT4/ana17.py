import math, os, sys, glob
N = '/home/bas/tien-experimenten/nacht/'
C4P_TRUE = 0.307494878758893163971500197690
C_TH = 3.3125
def rd(f):
    d = {}
    for l in open(f):
        a = l.split()
        if len(a) == 2:
            try: d[a[0]] = float(a[1])
            except ValueError: pass
    return d
def efile(x):
    for f in glob.glob(N + 'x*/**/e*.txt', recursive=True):
        b = os.path.basename(f)
        e = int(round(math.log2(x)))
        if b == f'e{x}.txt' or (2 ** e == x and b == f'e{e}.txt'):
            d = rd(f)
            if d.get('x') == x and 'diag' in d: return d
    return None
def oldhl(x):
    for d in ['x5_cdecay', 'x14_c3more', 'x15_denoise', 'x16_ctheory']:
        f = N + d + f'/hl/hl{x}.txt'
        if os.path.exists(f): return rd(f)
    return None
rows = []
for f in sorted(glob.glob('prod/hl17_*.txt'), key=lambda s: int(s.split('_')[1].split('.')[0])):
    h = rd(f)
    if 'd4cf_est' not in h: continue
    x = int(h['x']); e = efile(x); o = oldhl(x)
    D = e['diag']; k = e['kappa']
    eps = C4P_TRUE / h['C4p'] - 1
    t4n = (h['d4cf_est'] + eps * (h['d4cf_est'] + h['sumS2W2'])) / D; sn = h['d4cf_se'] / D
    t4w = (h['d4w_est'] + eps * (h['d4w_est'] + h['sumS2W2'])) / D; sw = h['d4w_se'] / D
    t3 = h['n3x2_hl'] / D; w1 = 2 * h['sumS2W'] / D
    corr_c4 = eps * (h['d4cf_est'] + h['sumS2W2']) / D
    if o:
        t4o = o['d4_est'] / D; so = o['d4_se'] / D
        epso = C4P_TRUE / o['C4p'] - 1
        c4o = epso * (o['d4_est'] + o['sumS2W2']) / D
    else:
        t4o = so = c4o = float('nan')
    rows.append(dict(x=x, k=k, t3=t3, w1=w1, t4n=t4n, sn=sn, t4w=t4w, sw=sw, t4o=t4o, so=so, c4o=c4o, c4n=corr_c4, K=h.get('K', 0)))
print('x            T4_new(cf)    se_new   T4_w       se_w     T4_old      se_old   old-new   z     c_new   +-     c_old   C4p_corr_old')
for r in rows:
    d = r['t4o'] - r['t4n']; z = d / math.hypot(r['so'], r['sn'])
    cn = (r['k'] - 1 - r['t3'] - r['t4n']) / r['w1']; co = (r['k'] - 1 - r['t3'] - r['t4o']) / r['w1']
    r.update(d=d, z=z, cn=cn, co=co)
    print(f"{r['x']:>10d}  {r['t4n']:+.5f}  {r['sn']:.5f}  {r['t4w']:+.5f}  {r['sw']:.5f}  {r['t4o']:+.5f}  {r['so']:.5f}  {d:+.5f}  {z:+.2f}  {cn:.3f}  {r['sn']/r['w1']:.3f}  {co:.3f}  {r['c4o']:+.1e}")
ok = [r for r in rows if not math.isnan(r['d'])]
if ok:
    w = [1 / (r['so'] ** 2 + r['sn'] ** 2) for r in ok]
    m = sum(wi * r['d'] for wi, r in zip(w, ok)) / sum(w); s = 1 / math.sqrt(sum(w))
    print(f'pooled old-new (all {len(ok)} x): {m:+.5f} +- {s:.5f}  z={m/s:+.2f}')
    rel = [r['d'] / abs(r['t4n']) for r in ok]; wr = [1 / ((r['so'] ** 2 + r['sn'] ** 2) / r['t4n'] ** 2) for r in ok]
    mr = sum(a * b for a, b in zip(wr, rel)) / sum(wr); sr = 1 / math.sqrt(sum(wr))
    print(f'pooled relative (old-new)/|T4|: {mr*100:+.3f}% +- {sr*100:.3f}%')
    need = [(r['co'] - C_TH) * r['w1'] for r in ok]
    dev = [(r['t4n'] - r['t4o'] - nd) for r, nd in zip(ok, need)]
    mh = sum(wi * dv for wi, dv in zip(w, dev)) / sum(w)
    print(f'H16 (T4 shift explains c_th={C_TH}): mean needed shift {sum(need)/len(need):+.5f}; pooled (new-old)-needed {mh:+.5f} +- {s:.5f} z={mh/s:+.2f}')
