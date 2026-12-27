"""What sits at the seam. Usage: seam.py <exp> <nY> <out.json>"""
import sys, json, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block, spearman_lag

def sp(u, v):
    n = len(u)
    if n < 8: return float('nan')
    ru = np.empty(n); ru[np.argsort(u, kind='stable')] = np.arange(n)
    rv = np.empty(n); rv[np.argsort(v, kind='stable')] = np.arange(n)
    ru -= ru.mean(); rv -= rv.mean()
    den = math.sqrt((ru*ru).sum() * (rv*rv).sum())
    return float((ru*rv).sum()/den) if den > 0 else float('nan')

exp, nY, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = np.random.default_rng(294)
base = 10**exp
Ys = [int(base + rng.integers(1, base//8)) for _ in range(nY)]
res = {'exp': exp, 'per_Y': []}
for Y in Ys:
    d = block(Y); nar = d['narrow']; psi = d['psi']
    idx = np.where(nar)[0]
    adj = idx[1:][(idx[1:] - idx[:-1]) == 1]; i0 = adj - 1
    st, en, L, B, k = d['st'], d['en'], d['L'], d['B'], d['k']
    cs = np.r_[0.0, np.cumsum(psi)]
    row = {'Y': Y, 'nadj': int(len(adj))}
    # (a) key recurrence: is the argmin flip-flopping at creases?
    key = k.astype(np.int64)*10**12 + d['n']*10**6 + d['j']
    row['key_lag2'] = float((key[:-2] == key[2:]).mean())
    row['key_recur'] = float(1 - len(np.unique(key))/len(key))
    row['k_lag2_same'] = float((k[:-2] == k[2:]).mean())
    # (b) seam sub-sums: last g of p vs first g of p+1
    row['seamcov'] = {}
    covfull = float(np.cov(B[i0], B[adj])[0,1]) if len(adj) > 3 else float('nan')
    row['cov_full'] = covfull
    for g in (1, 2, 3, 5):
        endp  = cs[np.minimum(en[i0]+1, len(psi))] - cs[np.maximum(en[i0]+1-g, st[i0])]
        strt  = cs[np.minimum(st[adj]+g, en[adj]+1)] - cs[st[adj]]
        row['seamcov'][str(g)] = {
            'cov_end_start': float(np.cov(endp, strt)[0,1]),
            'frac_of_full': float(np.cov(endp, strt)[0,1]/covfull) if covfull else None,
            'sp': sp(endp, strt)}
    # (c) does it live in short runs?
    for tag, sel in (('both_long', (L[i0] >= 20) & (L[adj] >= 20)),
                     ('both_short', (L[i0] < 20) & (L[adj] < 20))):
        row[tag] = {'n': int(sel.sum()),
                    'sp': sp(B[i0][sel], B[adj][sel]) if sel.sum() >= 8 else None}
    # (d) psi bias by position in run
    row['psi_pos'] = {}
    for off in (0, 1, 2):
        sel_s = st + off; sel_s = sel_s[sel_s <= en]
        sel_e = en - off; sel_e = sel_e[sel_e >= st]
        row['psi_pos']['start+%d' % off] = float(psi[sel_s].mean())
        row['psi_pos']['end-%d' % off] = float(psi[sel_e].mean())
    interior = np.ones(len(psi), bool)
    for off in (0,1,2):
        interior[np.minimum(st+off, en)] = False; interior[np.maximum(en-off, st)] = False
    row['psi_pos']['interior'] = float(psi[interior].mean())
    row['psi_all'] = float(psi.mean())
    res['per_Y'].append(row)

def pool(f):
    v = [f(r) for r in res['per_Y']]
    v = [x for x in v if x is not None and not (isinstance(x,float) and math.isnan(x))]
    return float(np.mean(v)) if v else None
p = {'key_lag2': pool(lambda r: r['key_lag2']), 'key_recur': pool(lambda r: r['key_recur']),
     'k_lag2_same': pool(lambda r: r['k_lag2_same']),
     'long': pool(lambda r: r['both_long']['sp']), 'short': pool(lambda r: r['both_short']['sp']),
     'nlong': pool(lambda r: r['both_long']['n']), 'nshort': pool(lambda r: r['both_short']['n']),
     'frac': {g: pool(lambda r,g=g: r['seamcov'][g]['frac_of_full']) for g in ('1','2','3','5')},
     'psi_pos': {kk: pool(lambda r,kk=kk: r['psi_pos'][kk]) for kk in res['per_Y'][0]['psi_pos']}}
res['pooled'] = p
json.dump(res, open(out,'w'), indent=1)
print("exp=%d" % exp)
print("  key recurs (1 - uniq/n) %.4f | key[i]==key[i+2] %.4f | k[i]==k[i+2] %.4f"
      % (p['key_recur'], p['key_lag2'], p['k_lag2_same']))
print("  seam cov fraction of full cov, g=1,2,3,5: %s"
      % " ".join("%.3f" % p['frac'][g] for g in ('1','2','3','5')))
print("  rho both-long(L>=20) %s (n=%.0f) | both-short %s (n=%.0f)"
      % ("%.4f"%p['long'] if p['long'] else "na", p['nlong'],
         "%.4f"%p['short'] if p['short'] else "na", p['nshort']))
print("  mean psi: " + " ".join("%s=%+.4f" % (kk, v) for kk, v in p['psi_pos'].items()))
