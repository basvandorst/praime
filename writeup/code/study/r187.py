"""Round 187: elliptic-curve Frobenius labels against the prime's position (11a1 read, 37a1 reported).
usage: R187_L0=1e9 R187_L1=1.1e9 R187_OUT=r187_1e9.json python3 r187.py"""
import os, json, math, time
import numpy as np, cypari2
import common as C, r186
pari = cypari2.Pari()
L0 = int(float(os.environ.get('R187_L0', 1e9))); L1 = int(float(os.environ.get('R187_L1', 1.1e9)))
OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'study', os.environ.get('R187_OUT', 'r187_1e9.json'))
t = time.time(); P = []
for s in range(L0, L1, 10 ** 8):
    P.append(np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s)
P = np.concatenate(P); lam = math.log((L0 + L1) / 2)
r186.P = P; r186.lam = lam; r186.rng = np.random.default_rng(187)
CURVES = {'11a1': ([0, -1, 1, -10, -20], -11), '37a1': ([0, 0, 1, -1, 0], 37)}
if os.environ.get('R187_ONLY'): CURVES = {k: v for k, v in CURVES.items() if k == os.environ['R187_ONLY']}
res = {'L0': L0, 'L1': L1, 'lambda': lam, 'primes': len(P)}
g = np.diff(P).astype(float)
def pearson(x, y):
    r = float(np.corrcoef(x, y)[0, 1]); return {'r': r, 'z': r * math.sqrt(len(x)), 'pass': abs(r) * math.sqrt(len(x)) < 3}
for name, (coef, disc) in CURVES.items():
    E = pari.ellinit(coef); t = time.time()
    ap = np.array([int(pari.ellap(E, int(p))) for p in P], dtype=np.int64); print('%s: a_p for %d primes, %d s' % (name, len(P), time.time() - t), flush=True)
    kron = np.array([int(pari.kronecker(disc, int(p))) for p in P])
    sel = kron == 1; lab = (ap % 2 == 0)
    r = {'binary': r186.readings('%s a_p even within kronecker +1' % name, lab, sel),
         'control': r186.readings('%s kronecker(%d, p) = +1 (congruence control)' % (name, disc), sel, np.ones(len(P), bool))}
    c = ap / (2 * np.sqrt(P.astype(float)))
    r['C1_gap_after'] = pearson(c[:-1], g); r['C1_gap_before'] = pearson(c[1:], g); r['C2_consecutive'] = pearson(c[:-1], c[1:])
    tw = g == 2; m_all = c[:-1].mean(); m_tw = c[:-1][tw].mean(); se = c.std() * math.sqrt(1 / tw.sum()); z = (m_tw - m_all) / se
    r['C3_twins'] = {'mean_all': m_all, 'mean_twin_first': m_tw, 'n_twin': int(tw.sum()), 'z': z, 'pass': abs(z) < 3}
    r['sato_tate_check'] = {'mean_c': float(c.mean()), 'mean_c2': float((c * c).mean()), 'expected_c2': 0.25}
    print('  C1 gap after z %+.2f, before %+.2f; C2 consecutive z %+.2f; C3 twins mean %.4f vs %.4f z %+.2f; <c^2> %.4f (ST 0.25)'
          % (r['C1_gap_after']['z'], r['C1_gap_before']['z'], r['C2_consecutive']['z'], m_tw, m_all, z, (c * c).mean()), flush=True)
    res[name] = r
json.dump(res, open(OUT, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else bool(o)); print('written', OUT)
