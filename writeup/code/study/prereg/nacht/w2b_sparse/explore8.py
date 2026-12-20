from model import *
rows = load('tri_train.txt')
N = 300
by = {}
for n in range(40, N + 1):
    if n % 2: continue
    for k in range(1, n, 2):
        if math.gcd(n, k) != 1: continue
        key = (n % 32, k % 8)
        b = by.setdefault(key, [0, 0.0]); b[0] += rows[(n, k)][0] == 1; b[1] += EC(n, k, None)
for key, v in sorted(by.items()):
    if v[1] > 0: print(key, v[0], round(v[1], 1))
