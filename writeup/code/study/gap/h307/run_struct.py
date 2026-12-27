import sys, random, json
sys.path.insert(0, '.')
from grid import forced_measured, forced_T, piece

random.seed(20261227)
rows = []
named = [('1e8', 10**8), ('1e10', 10**10), ('1e12', 10**12),
         ('1e12+1', 10**12+1), ('999999999989', 999999999989)]
for lab, Y in named:
    n, ns, nsp, l, M, x0, c = forced_measured(Y)
    rows.append([lab, c/x0, n, forced_T(Y), ns, l, 1000.0*ns/l])
for _ in range(8):
    x0 = random.randrange(10**5, 10**6)
    c  = random.randrange(int(0.3*x0), int(1.7*x0))
    Y  = x0*x0 + c
    n, ns, nsp, l, M, x0b, cb = forced_measured(Y)
    rows.append(['rand c/x0=%.2f' % (cb/x0b), cb/x0b, n, forced_T(Y), ns, l, 1000.0*ns/l])

print('%-18s %9s %7s %7s %7s %7s %11s' % ('Y', 'c/x0', 'T_meas', 'T_pred', '|S-|', 'l', '|S-|/l*1e3'))
bad = 0
for r in rows:
    print('%-18s %9.5f %7d %7d %7d %7d %11.3f' % tuple(r))
    if abs(r[2] - r[3]) > 1: bad += 1
print()
print('P3 violations (|T_meas - T_pred| > 1):', bad, 'of', len(rows))
nz = [r for r in rows if r[1] >= 0.3 and r[2] != 0]
print('P3 second part: random Y with c/x0 in [0.3,1.7] and T != 0:', len(nz))
json.dump(rows, open('struct.json', 'w'), indent=1)
