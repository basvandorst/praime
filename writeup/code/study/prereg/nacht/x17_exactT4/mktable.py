import math, glob, json, os
exec(open('ana17.py').read().split("rows = []")[0])
x16 = {p['x']: (p['t4'], p['sfit']) for p in json.load(open(N + 'x16_ctheory/PRED16.json'))['pred']}
def load(pattern, tag):
    out = []
    for f in glob.glob(pattern):
        h = rd(f)
        if 'd4cf_est' not in h: continue
        x = int(h['x']); e = efile(x); D = e['diag']
        eps = C4P_TRUE / h['C4p'] - 1
        t4 = (h['d4cf_est'] + eps * (h['d4cf_est'] + h['sumS2W2'])) / D
        se = h['d4cf_se'] / D
        same = h['d4_se'] / h['d4cf_se']
        o = oldhl(x)
        out.append((x, tag, t4, se, o['d4_est'] / D if o else None, o['d4_se'] / D if o else None, same))
    return out
rows = load('prod/hl17_*.txt', 'registered') + load('val/hl17_*.txt', 'pre-registration validation')
rows.sort(key=lambda r: -r[0])
print('| x | run | T4_new | se_new | T4_old (hl7 file) | se_old | old - new (z) | X16 interpolated T4 | same-sample se ratio hl7/hl17 |')
print('|---|---|---|---|---|---|---|---|---|')
for x, tag, t4, se, to, so, same in rows:
    oc = f'{to:+.5f} | {so:.5f} | {to - t4:+.5f} ({(to - t4) / math.hypot(so, se):+.2f})' if to is not None else 'none |  | '
    xi = f'{x16[x][0]:+.5f} +- {x16[x][1]:.5f}' if x in x16 else ''
    print(f'| {x} | {tag} | {t4:+.5f} | {se:.5f} | {oc} | {xi} | {same:.2f} |')
