import json, math
from pent_model import *
out = {}
st, fr = odd_irr_stats('pent_train.txt', 30, 80)
st2, fr2 = odd_irr_stats('pent_samp_train.txt', 100, 200)
for k, v in st2.items():
    for i in range(4): st[k][i] += v[i]
fr.update(fr2)
O = sum(v[0] for v in st.values()); E = sum(v[1] for v in st.values()); V = sum(v[2] for v in st.values())
out['P5_train'] = {'obs': O, 'exp': E, 'ratio': O / E, 'ratio_se': math.sqrt(V) / E, 'per_class': {k: [v[0], round(v[1], 1), round(v[0] / v[1], 4)] for k, v in sorted(st.items())}}
def fit(pts):
    sw = sx = sy = sxx = sxy = 0.0
    for x, y, w in pts:
        sw += w; sx += w * x; sy += w * y; sxx += w * x * x; sxy += w * x * y
    det = sw * sxx - sx * sx
    L = (sxx * sy - sx * sxy) / det; c = (sw * sxy - sx * sy) / det
    return L, c, sxx / det, sw / det, -sx / det
P6 = {}
for res in range(8):
    pts = []
    for n, v in fr.items():
        if n % 8 != res or n < 60: continue
        s = sum(v); p = v[1] / s
        pts.append((1.0 / n, p, s / (p * (1 - p))))
    L, c, vLL, vcc, vLc = fit(pts)
    chi = sum(w * (y - L - c * x) ** 2 for x, y, w in pts) / (len(pts) - 2)
    P6[res] = {'L': L, 'c': c, 'vLL': vLL * chi, 'vcc': vcc * chi, 'vLc': vLc * chi, 'chi2dof': chi, 'npts': len(pts)}
out['P6_fit'] = P6
json.dump(out, open('pent_calib.json', 'w'), indent=1)
print(json.dumps(out['P5_train'], indent=1))
for r, v in P6.items(): print(r, {k: round(x, 4) for k, x in v.items()})
