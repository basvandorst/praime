"""Analysis of the pre-registered mod-6 sample (sample_mod6.sh, RESEARCH.md section 3): M(x) mod 6 at x log-uniform in
[10^21, 10^22.5], and the pair (M(x), M(2x)) mod 6. Predictions written before the run (21 Dec 2026): uniform over the
six classes (chi2, 5 df, < 11.07) and no dependence in the 6 x 6 pair table (chi2, 25 df, < 37.65).
M mod 6 is assembled from M mod 3 (column r3) and M mod 2 (column r2) by the Chinese remainder theorem.
usage: python3 mod6_analyze.py ../../../data/study/parity/mod6_samples.txt"""
import sys
from collections import Counter

rows = [l.split() for l in open(sys.argv[1]) if l.strip() and l.split()[0] != 'done']
rows = [(int(x), int(a), int(b), int(c), int(d)) for x, a, b, c, d in rows]
crt = lambda r3, r2: next(m for m in range(6) if m % 3 == r3 and m % 2 == r2)
m1 = [crt(a, b) for _, a, b, _, _ in rows]; m2 = [crt(c, d) for _, _, _, c, d in rows]
n = len(rows)
print('samples: %d, x from %.3g to %.3g' % (n, min(r[0] for r in rows), max(r[0] for r in rows)))
# single-value test (M(x) mod 6; M(2x) is reported too but the registered test is M(x))
for name, m in (('M(x)', m1), ('M(2x)', m2)):
    c = Counter(m); chi = sum((c[k] - n / 6) ** 2 / (n / 6) for k in range(6))
    print('%s mod 6: counts %s, chi2 = %.2f on 5 df (%s 11.07) %s' % (name, [c[k] for k in range(6)], chi, '<' if chi < 11.07 else '>=', 'uniform' if chi < 11.07 else 'NOT uniform at 5 %'))
# mod 2 and mod 3 separately (the two parities computed by different routines)
for name, idx in (('M(x) mod 2', 2), ('M(x) mod 3', 1)):
    vals = [r[idx] for r in rows]; c = Counter(vals); k = 2 if idx == 2 else 3
    chi = sum((c[v] - n / k) ** 2 / (n / k) for v in range(k))
    print('   %s: counts %s, chi2 = %.2f on %d df' % (name, [c[v] for v in range(k)], chi, k - 1))
# pair test
T = Counter(zip(m1, m2)); r = Counter(m1); s = Counter(m2)
chi = sum((T[(i, j)] - r[i] * s[j] / n) ** 2 / (r[i] * s[j] / n) for i in range(6) for j in range(6) if r[i] and s[j])
print('pair (M(x), M(2x)) mod 6: chi2 of independence = %.2f on 25 df (%s 37.65) %s' % (chi, '<' if chi < 37.65 else '>=', 'independent' if chi < 37.65 else 'DEPENDENT at 5 %'))
print('   (expected cells %.1f each; with fewer than 5 per cell the chi2 approximation is rough)' % (n / 36))
print('   agreement M(x) = M(2x) mod 6: %d of %d (uniform independent: %.1f)' % (sum(a == b for a, b in zip(m1, m2)), n, n / 6))
