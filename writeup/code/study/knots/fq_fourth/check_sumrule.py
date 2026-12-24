# Aggregated checks from the exact Q4 tables (m4 logs + rows.jsonl): sum rule and Theorem 1(4).
import re, json, glob
Q4 = {}; Q2 = {}; I = {}
for fn in glob.glob('m4_*.log'):
    for line in open(fn):
        m = re.match(r'q=(\d+) n=(\d+) d=(\d+) #g=\d+ I=(\d+) \| .*Q2=(-?\d+) Q4=(-?\d+)', line)
        if m:
            q, n, d, i, q2, q4 = map(int, m.groups()); Q4[q, n, d] = q4; Q2[q, n, d] = q2; I[q, n] = i
for line in open('rows.jsonl'):
    r = json.loads(line); Q4[r['q'], r['n'], r['d']] = r['Q4']; Q2[r['q'], r['n'], r['d']] = r['Q2']; I[r['q'], r['n']] = r['I']
for (q, n) in sorted(I):
    i = I[q, n]; Q4[q, n, 0] = i * (i - 1) * (i - 2) * (i - 3); Q2[q, n, 0] = i * (i - 1)   # g = 1: all symbols 1
    if all((q, n, d) in Q4 for d in range(2 * n + 1)):
        s = sum(Q4[q, n, d] for d in range(2 * n + 1)); print('q=%d n=%d sum_{d<=2n} Q4 = %d, 4 Q4(n,0) = %d  %s' % (q, n, s, 4 * Q4[q, n, 0], 'PASS' if s == 4 * Q4[q, n, 0] else 'FAIL'))
    if (q, n, 2 * n + 1) in Q4:
        lhs = Q4[q, n, 2 * n + 1]; rhs = q * Q4[q, n, 2 * n] + 4 * (Q4[q, n, 1] - q * Q4[q, n, 0]); print('q=%d n=%d Theorem 1(4): Q4(n,2n+1) = %d, q Q4(n,2n) + 4[Q4(n,1) - q Q4(n,0)] = %d  %s' % (q, n, lhs, rhs, 'PASS' if lhs == rhs else 'FAIL'))
    if all((q, n, d) in Q2 for d in range(n + 1)):
        s = sum(Q2[q, n, d] for d in range(n + 1)); print('q=%d n=%d pair sum rule (Theorem 2\'): %d %s' % (q, n, s, 'PASS' if s == 0 else 'FAIL'))
    # kappa4 at d = 2n per I^2 from rows
print('kappa4/I^2 at d = 2n:')
for line in open('rows.jsonl'):
    r = json.loads(line)
    if r['d'] == 2 * r['n']: print('  q=%d n=%d: %.5f' % (r['q'], r['n'], r['kappa4_f'] / r['I'] ** 2))
