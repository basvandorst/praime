import itertools, sys
def pmod(a, b):
    a = a[:]
    while len(a) >= len(b):
        c = a[-1] * b[-1] % 3
        s = len(a) - len(b)
        for i in range(len(b)):
            a[s + i] = (a[s + i] - c * b[i]) % 3
        while a and a[-1] == 0:
            a.pop()
    return a
def monics(d):
    for t in itertools.product(range(3), repeat=d):
        yield list(t) + [1]
def irreducible(f):
    d = len(f) - 1
    for e in range(1, d // 2 + 1):
        for g in monics(e):
            if not pmod(f, g):
                return False
    return True
n = int(sys.argv[1])
P = set()
for f in monics(n):
    if irreducible(f):
        P.add(tuple(f[:n]))
Pl = list(P)
c = 0
for a in Pl:
    for b in Pl:
        if a == b:
            continue
        cc = tuple((-x - y) % 3 for x, y in zip(a, b))
        if cc in P and cc != a and cc != b:
            c += 1
A2 = 0
from collections import Counter
cnt = Counter()
for a in Pl:
    for b in Pl:
        if a != b:
            cnt[tuple((y - x) % 3 for x, y in zip(a, b))] += 1
print("n", n, "I", len(P), "sumN3", c, "sumA2", sum(v * v for v in cnt.values()))
