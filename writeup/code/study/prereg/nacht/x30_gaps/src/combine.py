import sys
def parse(path):
    out = []
    for line in open(path):
        t = line.split()
        out.append(t)
    return out
files = sys.argv[2:]
data = [parse(f) for f in files]
res = []
for rows in zip(*data):
    t0 = rows[0]
    if t0[0] == 'K':
        nc = sum(int(r[9]) for r in rows)
        ln = sum(int(r[7]) for r in rows)
        res.append(' '.join(t0[:5] + ['combined', str(len(rows)), 'len', str(ln), 'ncore', str(nc), 'rho', t0[11]]))
    elif t0[0] in 'SM':
        res.append(t0[0] + ' ' + ' '.join(repr(sum(float(r[i]) for r in rows)) for i in range(1, len(t0))))
    elif t0[0] == 'J':
        res.append('J ' + t0[1] + ' ' + ' '.join(repr(sum(float(r[i]) for r in rows)) for i in range(2, len(t0))))
open(sys.argv[1], 'w').write('\n'.join(res) + '\n')
