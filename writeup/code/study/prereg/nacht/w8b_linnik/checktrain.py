import sys, math
from analyze import parse
from kt import I
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063, 12.0063, 13.0063]
def vr_pred(D, j):
    k = D + j
    Ip = I(k) - (1 if j == 0 else 0)
    Phi = 2 ** D - 1
    if j <= 2:
        return 1 - Ip / Phi
    return 1 - Ip / Phi + I(k) / 2 ** k * (2 ** j - A[j])
for D in range(9, 13):
    rows = [r for r in parse(f'train/irr_{D}.txt') if r['M'] > 0]
    N = len(rows)
    s = []
    for j in range(0, 7):
        k = D + j
        v = [r['VRE'][k] for r in rows if r['VRE'].get(k, float('nan')) == r['VRE'].get(k, float('nan'))]
        if len(v) < N: break
        mu = sum(v) / len(v)
        s.append(f"j{j} {mu - vr_pred(D, j):+.4f}")
    print(D, 'VR obs-pred:', ' '.join(s))
    s = []
    for j in range(2, 7):
        n = D + j
        o = sum(r['obsE'][n] for r in rows) / N
        st = sum(r['STE'][n] for r in rows) / N
        others = {key: sum(r[key + 'E'][n] for r in rows) / N for key in ('U', 'S1', 'S3', 'KT')}
        best = min(others.values(), key=lambda x: abs(x - o))
        s.append(f"j{j} obs/ST={o / st:.4f} ST_best={abs(st - o) <= abs(best - o)} obs<ST={o < st}")
    print('   ', '; '.join(s))
    G = [(r['obsGE'][D - 1] - r['obsGE'][D], r['obsGE'][D] - r['obsGE'][D + 1]) for r in rows]
    print('    G hits at D, D+1:', sum(a for a, b in G), sum(b for a, b in G))
