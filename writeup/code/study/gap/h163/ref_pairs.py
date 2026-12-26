# gapH163 (referee of h157): exponent-pair savings for the type-I inner sums over p' at fixed q,
# using the whole A-iterate family (not only (1/6,2/3)).  Pair bound: sum_{p'~P} e(f) << (F/P)^k P^l, F = P f'(P) = sqrt(q P Y) (j=1).
# Saving sigma = (F/P)^k P^(l-1); nontrivial iff F < P^(1+(1-l)/k).
# (a) asymptotic exponents: q = Y^a, dyadic block p' ~ Y^b; sigma exponent e(a,b) = min_pairs [k((1+a-b)/2) - (1-l) b].
# (b) finite Y from the h144 tables: per direction, its dyadic (q, p') block; weight = sup|g_v|; report the weighted bound/trivial.
import sys, math, json, numpy as np
sys.path.insert(0, '.')
from common import *
CP = 0.692543094

def A(k, l): return (k / (2 * k + 2), (k + l + 1) / (2 * k + 2))
def B(k, l): return (l - 0.5, k + 0.5)
base = [(0.0, 1.0), (0.5, 0.5), (1/6, 2/3), (13/84, 55/84), (32/205, 269/410)]
pairs = set()
for p in base:
    cur = p
    for m in range(0, 9):
        pairs.add((round(cur[0], 12), round(cur[1], 12))); pairs.add(tuple(round(x, 12) for x in B(*cur)))
        cur = A(*cur)
pairs = sorted(pairs)

def sigma_exp(a, b):
    """best saving exponent (negative = saving) for q=Y^a, block p'~Y^b, F = Y^((1+a+b)/2)"""
    f = (1 + a + b) / 2
    best = (1e9, None)
    for k, l in pairs:
        e = k * (f - b) + (l - 1) * b
        if e < best[0]: best = (e, (k, l))
    return best

out = {}
# (a) asymptotic table, P = n_max/q regime (b = 1/3 - a) and the square block (b = a), and the band-limited regime (b = a + 0.18 when below)
rows = []
for a in np.linspace(0.0, 1/6, 35):
    b_top = 1/3 - a            # p' up to n_max/q: the longest dyadic block
    b_sq = a                   # the block p' ~ q
    b_band = min(a + 0.18, b_top)   # band limit p' < S q, S = Y^0.18
    rows.append(dict(a=float(a), e_top=sigma_exp(a, b_top)[0], pair_top=sigma_exp(a, b_top)[1], e_sq=sigma_exp(a, b_sq)[0], pair_sq=sigma_exp(a, b_sq)[1], e_band=sigma_exp(a, b_band)[0]))
    print(f"a=log_Y q={a:.4f}: block p'~n_max/q: e={rows[-1]['e_top']:+.5f} pair={rows[-1]['pair_top']}; square block p'~q: e={rows[-1]['e_sq']:+.5f} pair={rows[-1]['pair_sq']}; band block: e={rows[-1]['e_band']:+.5f}")
out['asymptotic'] = rows
# (1/6,2/3)-only version for comparison
def sigma_exp_pair(a, b, k, l):
    f = (1 + a + b) / 2; return k * (f - b) + (l - 1) * b
print("(1/6,2/3) only, top block: zero crossing a where e=0:", [round(a, 4) for a in np.linspace(0, 1/6, 1001) if abs(sigma_exp_pair(a, 1/3 - a, 1/6, 2/3)) < 2e-4][:3])

# (b) finite Y: per-direction dyadic block savings with the best pair, weighted by sup|g_v|
fin = {}
for Y0 in (10**8, 10**10, 10**12):
    tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
    Q, Pp, Nn, F, M, kap = (tab[k] for k in ("Q", "Pp", "Nn", "F", "M", "kap"))
    G = F - kap[:, None] * M; G -= G.mean(1, keepdims=True); sup = np.abs(G).max(1)
    lam = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
    sel = lam < 8; sup = sup * sel
    # dyadic block of p' within fixed q
    blk = np.floor(np.log2(Pp)).astype(int)
    best = np.ones(len(Q)); best16 = np.ones(len(Q)); bestpair = {}
    keys = {}
    for i in range(len(Q)):
        keys.setdefault((int(Q[i]), int(blk[i])), []).append(i)
    for (q, bb), idx in keys.items():
        idx = np.array(idx); P = len(idx)
        if P < 2: continue
        Pm = float(Pp[idx].mean()); Fq = math.sqrt(q * Pm * Y0)
        s16 = (Fq / P) ** (1/6) * P ** (2/3 - 1)
        sb = 1.0; bp = None
        for k, l in pairs:
            s = (Fq / P) ** k * P ** (l - 1)
            if s < sb: sb, bp = s, (k, l)
        best[idx] = min(1.0, sb); best16[idx] = min(1.0, s16); bestpair[(q, bb)] = bp
    r = dict(trivial=float(sup.sum()), bound_best=float((sup * best).sum()), bound_16=float((sup * best16).sum()),
             share_nosave_best=float(sup[best >= 0.999].sum() / sup.sum()), share_nosave_16=float(sup[best16 >= 0.999].sum() / sup.sum()),
             share_q_gt_Y19=float(sup[Q > Y0 ** (1/9)].sum() / sup.sum()), share_q_gt_5p3Y19=float(sup[Q > 5.3 * Y0 ** (1/9)].sum() / sup.sum()),
             mu=CP * Y0 ** (1/3) * (0.5 - BETA) * math.log(Y0))
    r['ratio_best'] = r['bound_best'] / r['trivial']; r['ratio_16'] = r['bound_16'] / r['trivial']
    # worst saving among blocks carrying weight (>= 0.5% of trivial each)
    ws = []
    for (q, bb), idx in keys.items():
        w = sup[np.array(idx)].sum()
        if w > 0.005 * sup.sum(): ws.append((float(best[idx[0]]), q, bb, float(w / sup.sum())))
    ws.sort(reverse=True); r['worst_blocks'] = ws[:6]
    fin[str(Y0)] = r
    print(f"Y={Y0:.0e}: trivial {r['trivial']:.1f} (={r['trivial']/r['mu']:.3f} mu); best-pair bound {r['bound_best']:.1f} ratio {r['ratio_best']:.3f}; (1/6,2/3)-only ratio {r['ratio_16']:.3f}; "
          f"weight with NO saving: best {r['share_nosave_best']:.4f}, (1/6,2/3) {r['share_nosave_16']:.3f}; share q>Y^(1/9) {r['share_q_gt_Y19']:.3f}, q>5.3Y^(1/9) {r['share_q_gt_5p3Y19']:.3f}")
    print("   worst weighted blocks (sigma, q, log2 p', weight share):", [(round(a, 3), b, c, round(d, 3)) for a, b, c, d in r['worst_blocks']])
out['finite'] = fin
json.dump(out, open('ref_pairs.json', 'w'), indent=1, default=str)
