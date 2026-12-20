import sys, math
from analyze import parse
def corr(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y)); sx = math.sqrt(sum((a - mx) ** 2 for a in x)); sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx and sy else float('nan')
for path in sys.argv[1:]:
    rows = [r for r in parse(path) if r['M'] > 0]
    D = rows[0]['D']
    seen = set(); uniq = []
    from analyze import sigma
    for r in rows:
        if r['m'] in seen: continue
        seen.add(r['m']); seen.add(sigma(r['m'])); uniq.append(r)
    out = []
    for j in (3, 4, 5):
        n = D + j
        o = [r['obsE'][n] for r in uniq]
        st = [r['STE'][n] for r in uniq]
        v3 = [r['VRE'][D + 3] for r in uniq]
        vj = [sum(r['VRE'][D + i] for i in range(3, j + 1)) for r in uniq]
        out.append(f"j{j}: corr(obs,ST) {corr(o, st):+.3f} corr(obs,VR3) {corr(o, v3):+.3f} corr(obs,sumVR3..j) {corr(o, vj):+.3f}")
    print(D, len(uniq), '; '.join(out))
