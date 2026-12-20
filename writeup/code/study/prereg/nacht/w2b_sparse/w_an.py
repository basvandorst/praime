import sys, math
from collections import defaultdict
from pent_model import wloc
fin, fout = sys.argv[1], sys.argv[2]
st = defaultdict(lambda: [0, 0.0, 0.0]); fr = defaultdict(lambda: [0, 0])
for li, lo in zip(open(fin), open(fout)):
    ex = list(map(int, li.split())); r = int(lo)
    n = ex[0]
    if r < 0: continue
    fr[n % 8][r % 2] += 1
    if r % 2 == 0: continue
    g = 0
    for e in ex: g = math.gcd(g, e)
    if g != 1: continue
    p = 8.0 / n * wloc(ex[:-1], n)
    s = st[n % 8]; s[0] += r == 1; s[1] += p; s[2] += p * (1 - p)
O = sum(v[0] for v in st.values()); E = sum(v[1] for v in st.values()); V = sum(v[2] for v in st.values())
print('pooled obs %d exp %.1f ratio %.4f se %.4f' % (O, E, O / E, math.sqrt(V) / E))
print({k: (v[0], round(v[1], 1)) for k, v in sorted(st.items())})
print('odd fraction by n%8', {k: round(v[1] / sum(v), 3) for k, v in sorted(fr.items())})
