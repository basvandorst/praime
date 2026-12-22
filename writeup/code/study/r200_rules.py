"""Round 200: apply the registered rules (preregister/round200.txt) to r200_counts.json and r200_pred.json.
Output r200_rules.json and a text table."""
import json, math
import numpy as np
from sympy import totient

cnt = json.load(open('r200_counts.json')); pred = json.load(open('r200_pred.json'))
QS = [int(q) for q in pred['QS']]; GRID = pred['GRID']; X0 = 1e6
XT = GRID[-1]; LT = math.log(XT); EPS = math.log(LT) ** 2 / LT ** 2
MODELS = ('i', 'i0', 'ii', 'iip', 'iii')

def units(q): return [u for u in range(q) if math.gcd(u, q) == 1]

def gkey(c):
    for k in cnt['counts']['3']:
        if abs(float(k) - c) < 1e-6 * c: return k
    raise KeyError(c)

res = {'EPS': EPS, 'XT': XT, 'q': {}}
for q in QS:
    U = units(q); phi = len(U); C = cnt['counts'][str(q)]
    N = {c: np.array(C[gkey(c)], dtype=float).reshape(q, q) for c in GRID if c > X0}
    # octave dispersion, model (i) scaled to the observed total per octave and class a
    oct_edges = [X0 * 2 ** j for j in range(14)]
    Nocts = [np.array(C[gkey(c)], dtype=float).reshape(q, q) for c in oct_edges[1:]]
    Nocts = [Nocts[0]] + [Nocts[j] - Nocts[j - 1] for j in range(1, len(Nocts))]
    def P_at(m, x):
        k = GRID.index(x) if x in GRID else None
        out = np.zeros((q, q))
        for a in U:
            for b in U:
                row = pred['pred'][str(q)][m][f"{a},{b}"]
                if k is not None: out[a, b] = row[k]
        return out
    # increments of model (i) at the octave edges: interpolate the li-form directly
    import mpmath as mp
    c1 = pred['c1'][str(q)]; c2 = pred['c2'][str(q)]
    def los(x, a, b):
        L = math.log(x); return float(mp.li(x)) / phi ** 2 * (1 + c1[f"{a},{b}"] * math.log(L) / L + c2[f"{a},{b}"] / L)
    disp = {}
    for a in U:
        for b in U:
            e = []
            for j in range(len(Nocts)):
                lo_, hi_ = oct_edges[j], oct_edges[j + 1]
                dP = {bb: los(hi_, a, bb) - los(lo_, a, bb) for bb in U}
                tot_obs = sum(Nocts[j][a, bb] for bb in U); tot_P = sum(dP.values())
                dPab = dP[b] * tot_obs / tot_P
                e.append((Nocts[j][a, b] - dPab) / math.sqrt(dPab))
            e = np.array(e)
            disp[(a, b)] = max(1.0, float(np.mean(np.diff(e) ** 2) / 2))
    rows = {}; out_q = {'pairs': {}, 'rules': {}}
    for a in U:
        Na = sum(N[XT][a, b] for b in U)
        for b in U:
            f = N[XT][a, b] / Na
            se_f = math.sqrt(disp[(a, b)] * f * (1 - f) / Na)
            r = {'N': int(N[XT][a, b]), 'f': f, 'se_f': se_f, 'disp': disp[(a, b)]}
            for m in MODELS:
                P = P_at(m, XT); p = P[a, b] / sum(P[a, bb] for bb in U)
                r['p_' + m] = p; r['d_' + m] = f / p - 1; r['z_' + m] = (f - p) / se_f
            # grid history of d_i and d_ii at 1e8, 1e9
            for xx, tag in ((1e8, '1e8'), (1e9, '1e9')):
                k = min(range(len(GRID)), key=lambda i: abs(GRID[i] - xx)); x = GRID[k]
                Nax = sum(N[x][a, bb] for bb in U); fx = N[x][a, b] / Nax
                for m in ('i', 'ii', 'iip', 'iii'):
                    P = P_at(m, x); p = P[a, b] / sum(P[a, bb] for bb in U)
                    r[f'd_{m}_{tag}'] = fx / p - 1
            rows[(a, b)] = r; out_q['pairs'][f"{a},{b}"] = r
    # rules
    ss = {m: sum(r['d_' + m] ** 2 for r in rows.values()) for m in MODELS}
    maxz = {m: max(abs(r['z_' + m]) for r in rows.values()) for m in MODELS}
    maxd = {m: max(abs(r['d_' + m]) for r in rows.values()) for m in MODELS}
    R1 = maxd['i'] <= EPS and ss['i'] <= ss['i0'] / 4
    # R2 odd part
    R2 = True; r2rows = []
    for a in U:
        for b in U:
            if a >= b: continue
            r_ab, r_ba = rows[(a, b)], rows[(b, a)]
            pdiff = r_ab['p_i'] - r_ba['p_i']; fdiff = r_ab['f'] - r_ba['f']
            se = math.sqrt(r_ab['se_f'] ** 2 + r_ba['se_f'] ** 2)
            tested = q in (5, 8, 10) and abs(pdiff) > 5 * se
            ok = (not tested) or (np.sign(fdiff) == np.sign(pdiff) and abs(fdiff - pdiff) <= 0.25 * abs(pdiff) + 3 * se)
            R2 &= ok
            r2rows.append({'pair': f"{a},{b}", 'f_ab-f_ba': fdiff, 'pred_i': pdiff, 'pred_ii': r_ab['p_ii'] - r_ba['p_ii'], 'se': se, 'tested': tested, 'ok': ok})
    R3 = maxd['ii'] <= 0.25 * EPS and (maxz['i'] <= 3 or ss['ii'] <= ss['i'] / 4)
    R4 = (q == 4) or (ss['iii'] >= 4 * ss['i'] and maxz['iii'] > 5)
    out_q['rules'] = {'R1': bool(R1), 'R2': bool(R2), 'R3': bool(R3), 'R4': bool(R4), 'ss': ss, 'maxz': maxz, 'maxd': maxd, 'R2_rows': r2rows}
    res['q'][q] = out_q
    print(f"\nq = {q}: eps = {EPS:.4f}; R1 {R1}  R2 {R2}  R3 {R3}  R4 {R4 if q != 4 else 'n/a'}")
    print("  sum d^2: " + "  ".join(f"{m} {ss[m]:.2e}" for m in MODELS) + "   max|z|: " + "  ".join(f"{m} {maxz[m]:.1f}" for m in MODELS))
    print("  pair      N(1e10)     f          d_i      d_ii     d_ii'    d_iii   | z_i   z_ii  z_iii | d_i(1e8) d_ii(1e8) d_i(1e9) d_ii(1e9)")
    for (a, b), r in rows.items():
        print("  (%d,%d) %10d  %.6f  %+.5f %+.5f %+.5f %+.5f | %6.1f %6.1f %6.1f | %+.5f %+.5f %+.5f %+.5f" % (a, b, r['N'], r['f'], r['d_i'], r['d_ii'], r['d_iip'], r['d_iii'], r['z_i'], r['z_ii'], r['z_iii'], r['d_i_1e8'], r['d_ii_1e8'], r['d_i_1e9'], r['d_ii_1e9']))
    for rr in r2rows:
        if q in (5, 8, 10):
            print("  odd (%s): f_ab-f_ba %+.6f  pred_i %+.6f  pred_ii %+.6f  se %.6f  tested %s ok %s" % (rr['pair'], rr['f_ab-f_ba'], rr['pred_i'], rr['pred_ii'], rr['se'], rr['tested'], rr['ok']))
json.dump(res, open('r200_rules.json', 'w'), indent=1, default=str)
