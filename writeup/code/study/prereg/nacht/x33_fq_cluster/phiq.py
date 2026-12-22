"""phi(q,n) = -r_K * HL4 / (N I^2) from fqr.c output lines (q, HL4, kirk, rows)."""
import re, sys, math
def parse(text):
    out = []
    cur = {}
    for line in text.splitlines():
        if line.startswith('q '):
            m = re.match(r'q (\d+) n (\d+) N (\d+) I (\d+)', line); cur = dict(q=int(m[1]), n=int(m[2]), N=int(m[3]), I=int(m[4]))
        elif line.startswith('gold'):
            cur['gS'] = float(re.search(r'gS ([-\d.e+]+)', line)[1])
        elif line.startswith('HL4sumS4'):
            cur['HL4'] = float(re.search(r' HL4 ([-\d.e+]+)', line)[1])
        elif line.startswith('kirk'):
            cur['gateK'] = float(re.search(r'gateK ([-\d.e+]+)', line)[1]); cur['gateH'] = float(re.search(r'gateH ([-\d.e+]+)', line)[1])
            cur['rK'] = float(re.search(r'r_K ([-\d.e+]+)', line)[1])
        elif line.startswith('rows'):
            cur['sd'] = float(re.search(r'sd_blk ([-\d.e+]+)', line)[1]); out.append(cur); cur = {}
    return out
rows = []
for f in sys.argv[1:]:
    rows += parse(open(f).read())
print("q n N I | gate gS-(N-1/(q-1)) gateK gateH | r_K +- sd | N I^2/HL4 | phi +- sd")
for r in rows:
    u = r['N'] * r['I'] ** 2 / r['HL4']
    print("%d %2d %8d %6d | %+.1e %+.1e %+.1e | %+.4f +- %.4f | %7.2f | %+.4f +- %.4f" % (
        r['q'], r['n'], r['N'], r['I'], r['gS'] - (r['N'] - 1 / (r['q'] - 1)), r['gateK'], r['gateH'], r['rK'], r['sd'], u, -r['rK'] / u, r['sd'] / u))
