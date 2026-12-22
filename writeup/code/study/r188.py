"""Round 188: joint law of consecutive Sato-Tate values (11a1) and of (value, gap class) at 1e9; chi2 of independence."""
import json, math, os, time
import numpy as np, cypari2, common as C
pari = cypari2.Pari(); E = pari.ellinit([0, -1, 1, -10, -20])
L0, L1 = int(float(os.environ.get('R188_L0', 1e9))), int(float(os.environ.get('R188_L1', 1.1e9)))
P = np.concatenate([np.nonzero(C.primes_mask(s, 10 ** 8))[0].astype(np.int64) + s for s in range(L0, L1, 10 ** 8)])
t = time.time(); ap = np.array([int(pari.ellap(E, int(p))) for p in P], dtype=np.int64); print('a_p %d s' % (time.time() - t), flush=True)
c = ap / (2 * np.sqrt(P.astype(float))); g = np.diff(P)
edges = np.quantile(c, np.linspace(0, 1, 9)[1:-1]); oct_ = np.searchsorted(edges, c)
def chi2_indep(a, b, ka, kb):
    T = np.zeros((ka, kb)); np.add.at(T, (a, b), 1); e = T.sum(1, keepdims=True) * T.sum(0, keepdims=True) / T.sum()
    return float(((T - e) ** 2 / e).sum()), (ka - 1) * (kb - 1), T
gcls = np.digitize(g, [3, 5, 7, 13, 31])                       # 2 | 4 | 6 | 8-12 | 14-30 | >30
res = {}
x, df, _ = chi2_indep(oct_[:-1], oct_[1:], 8, 8); res['J1'] = {'chi2': x, 'df': df, 'rule': df + 3 * math.sqrt(2 * df), 'pass': x < df + 3 * math.sqrt(2 * df)}
print('J1 consecutive Sato-Tate octiles: chi2 %.1f on %d (rule %.1f) %s' % (x, df, res['J1']['rule'], 'pass' if res['J1']['pass'] else 'FAIL'))
x, df, _ = chi2_indep(oct_[:-1], gcls, 8, 6); res['J2'] = {'chi2': x, 'df': df, 'rule': df + 3 * math.sqrt(2 * df), 'pass': x < df + 3 * math.sqrt(2 * df)}
print('J2 Sato-Tate octile x gap class: chi2 %.1f on %d (rule %.1f) %s' % (x, df, res['J2']['rule'], 'pass' if res['J2']['pass'] else 'FAIL'))
cls = np.searchsorted(np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10]), P % 11)     # 10 classes mod 11
x, df, _ = chi2_indep(cls[:-1], gcls, 10, 6); res['control_mod11_gap'] = {'chi2': x, 'df': df}
print('control (p mod 11) x gap class: chi2 %.1f on %d' % (x, df))
x, df, _ = chi2_indep(cls[:-1], cls[1:], 10, 10); res['control_mod11_consecutive'] = {'chi2': x, 'df': df}
print('control (p mod 11) consecutive: chi2 %.1f on %d' % (x, df))
json.dump(res, open(os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'study', os.environ.get('R188_OUT', 'r188.json')), 'w'), indent=1)
