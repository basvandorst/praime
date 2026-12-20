from tri_lib import *
rows = load('tri_train.txt')
N = 300
sym_bad = sum(1 for (n, k), v in rows.items() if rows[(n, n - k)] != v)
swan_bad = 0; swan_tot = 0
for (n, k), (r, pat) in rows.items():
    if r < 0:
        continue
    s = swan_odd(n, k)
    swan_tot += 1
    if s is None or s != (r % 2 == 1):
        swan_bad += 1
print('symmetry mismatches', sym_bad, 'swan mismatches', swan_bad, 'of', swan_tot)
nsf = [(n, k) for (n, k), (r, p) in rows.items() if r < 0 and not (n % 2 == 0 and k % 2 == 0)]
print('non-squarefree with not both even:', nsf[:20], len(nsf))
T = {}; A = {}
for n in range(2, N + 1):
    T[n] = sum(1 for k in range(1, n) if rows[(n, k)][0] == 1)
    A[n] = sum(1 for k in range(1, n) if rows[(n, k)][0] > 0 and swan_odd(n, k))
for res in range(8):
    ns = [n for n in range(20, N + 1) if n % 8 == res]
    t = sum(T[n] for n in ns); a = sum(A[n] for n in ns)
    w = sum(T[n] * n for n in ns) / max(1, sum(A[n] for n in ns))
    print(res, 'T', t, 'A', a, 'sum T*n / sum A', round(sum(T[n]*n for n in ns)/max(1,a), 3) if a else None, 'sum T / sum A/n', round(t / sum(A[n] / n for n in ns), 3) if a else None)
tt = sum(T[n] for n in range(20, N + 1)); ee = sum(A[n] / n for n in range(20, N + 1))
print('overall T', tt, 'sum A/n', round(ee, 2), 'ratio', round(tt / ee, 3))
