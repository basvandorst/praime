"""Round 200, after registration (labelled as such in the note).  (a) Model (ii) formulated with the modulus 2q
(parity built in) compared with the same data: mod-6 prediction against the mod-3 counts (units 1 -> 1, 2 -> 5);
the mod-10 prediction against the mod-5 counts is already in r200_rules (identical data).  (b) The four-term
li-form expansion with the derived c_3', c_4' (r200_expand.json) at x = 1e10 against the data and the exact (ii).
Output: printed tables, r200_post.json."""
import json, math
import numpy as np
import mpmath as mp
from sympy import totient
from r200_lib import PairModel, units

cnt = json.load(open('r200_counts.json')); pred = json.load(open('r200_pred.json')); ex = json.load(open('r200_expand.json'))
GRID = pred['GRID']; X0 = 1e6; XT = GRID[-1]
def gkey(c):
    for k in cnt['counts']['3']:
        if abs(float(k) - c) < 1e-6 * c: return k
out = {}
# (a) mod-6 model (ii) on the mod-3 data
q6 = 6; pm = PairModel(q6, 2500); DU = 0.005
u = np.arange(math.log(X0), math.log(XT) + DU / 2, DU); u = u[:len(u) - (1 - len(u) % 2)]
w = np.ones(len(u)); w[1:-1:2] = 4; w[2:-1:2] = 2; w *= DU / 3; y = np.exp(u)
d6 = pm.densities(u, False)
P6 = {k: float(np.sum(w * v * y)) / q6 for k, v in d6.items()}
N3 = np.array(cnt['counts']['3'][gkey(XT)], float).reshape(3, 3)
m = {1: 1, 2: 5}
print("mod-3 data at 1e10 against model (ii) formulated mod 6 (post-registration):")
rows = {}
for a in (1, 2):
    Na = N3[a, 1] + N3[a, 2]; tot = sum(P6[(m[a], m[b])] for b in (1, 2))
    for b in (1, 2):
        f = N3[a, b] / Na; p6 = P6[(m[a], m[b])] / tot
        k = f"{a},{b}"; p3 = pred['pred']['3']['ii'][k][-1] / sum(pred['pred']['3']['ii'][f"{a},{bb}"][-1] for bb in (1, 2))
        rows[k] = dict(f=f, p_ii_mod3=p3, p_ii_mod6=p6, d_mod3=f / p3 - 1, d_mod6=f / p6 - 1)
        print("  (%d,%d): f %.6f  (ii) mod 3 %.6f (d %+.5f)   (ii) mod 6 %.6f (d %+.5f)" % (a, b, f, p3, f / p3 - 1, p6, f / p6 - 1))
out['mod6_on_mod3'] = rows
# (b) four-term li-form at 1e10
print("\nfour-term li-form li(x)/phi^2 (1 + c1 l/L + c2/L + (c3' l + c4')/L^2) at 1e10, fractions vs data and exact (ii):")
res4 = {}
for q in (3, 4, 8, 10):
    phi = int(totient(q)); U = units(q); hp = ex['highprec'][str(q)]
    N = np.array(cnt['counts'][str(q)][gkey(XT)], float).reshape(q, q)
    def P4(x, a, b):
        L = math.log(x); l = math.log(L); k = f"{a},{b}"
        return float(mp.li(x)) / phi ** 2 * (1 + pred['c1'][str(q)][k] * l / L + pred['c2'][str(q)][k] / L + (hp[k]['c3_li'] * l + hp[k]['c4_li']) / L ** 2)
    res4[q] = {}
    for a in U:
        Na = sum(N[a, b] for b in U); tot4 = sum(P4(XT, a, b) - P4(X0, a, b) for b in U)
        tot2 = sum(pred['pred'][str(q)]['ii'][f"{a},{b}"][-1] for b in U)
        for b in U:
            k = f"{a},{b}"; f = N[a, b] / Na; p4 = (P4(XT, a, b) - P4(X0, a, b)) / tot4; p2 = pred['pred'][str(q)]['ii'][k][-1] / tot2
            pi_ = pred['pred'][str(q)]['i'][k][-1] / sum(pred['pred'][str(q)]['i'][f"{a},{bb}"][-1] for bb in U)
            res4[q][k] = dict(f=f, p_i=pi_, p_4term=p4, p_ii=p2, d_i=f / pi_ - 1, d_4term=f / p4 - 1, d_ii=f / p2 - 1)
            print("  q=%2d (%d,%d): f %.6f | (i) d %+.5f | 4-term d %+.5f | exact (ii) d %+.5f" % (q, a, b, f, f / pi_ - 1, f / p4 - 1, f / p2 - 1))
out['fourterm'] = res4
json.dump(out, open('r200_post.json', 'w'), indent=1)

# (c) model (ii) formulated with the modulus Q = 6, 12, 24, 30 (primes 2 and 3 built in), summed to the classes mod q
print("\nmodel (ii) formulated mod Q, summed to the classes mod q (post-registration):")
outc = {}
for q, Q in ((3, 6), (4, 12), (8, 24), (5, 30), (10, 30)):
    phi = int(totient(q)); U = units(q); UQ = units(Q)
    pmQ = PairModel(Q, 2500); dQ = pmQ.densities(u, False)
    PQ = {k: float(np.sum(w * v * y)) / Q for k, v in dQ.items()}
    N = np.array(cnt['counts'][str(q)][gkey(XT)], float).reshape(q, q)
    outc[q] = {}
    worst = 0
    for a in U:
        Na = sum(N[a, b] for b in U)
        Pq = {b: sum(PQ[(aa, bb)] for aa in UQ for bb in UQ if aa % q == a and bb % q == b) for b in U}
        tot = sum(Pq.values())
        for b in U:
            f = N[a, b] / Na; p = Pq[b] / tot; d = f / p - 1
            # SE of f from r200_rules.json (same estimator)
            outc[q][f"{a},{b}"] = dict(f=f, p=p, d=d)
            worst = max(worst, abs(d))
            print("  q=%2d via Q=%2d (%d,%d): f %.6f  p %.6f  d %+.5f" % (q, Q, a, b, f, p, d))
    outc[q]['max_abs_d'] = worst
    print("   max |d| = %.5f" % worst)
out['modQ'] = outc
json.dump(out, open('r200_post.json', 'w'), indent=1)
