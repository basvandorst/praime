from collections import defaultdict, Counter
cls = defaultdict(list)
for line in open('pent_train.txt'):
    n, a, b, c, r, c1, c2 = map(int, line.split())
    if r < 0 or n < 12: continue
    cls[(n % 8, a % 8, b % 8, c % 8)].append((n, a, b, c, r % 2))
preds = {
 'some e = n/2': lambda n, a, b, c: 2 * a == n or 2 * b == n or 2 * c == n,
 'some e | 2n': lambda n, a, b, c: any((2 * n) % e == 0 for e in (a, b, c)),
 'a+c=n or a+b=n or b+c=n': lambda n, a, b, c: a + c == n or a + b == n or b + c == n,
 'a=2b or b=2c or a=2c': lambda n, a, b, c: a == 2 * b or b == 2 * c or a == 2 * c,
 'n>2a': lambda n, a, b, c: n > 2 * a,
 'c > n/2': lambda n, a, b, c: 2 * c > n,
 'a-b=b-c': lambda n, a, b, c: a - b == b - c,
}
exc = Counter(); maj = Counter(); ne = nm = 0
for key, rows in cls.items():
    par = [x[4] for x in rows]
    mino = min(sum(par), len(par) - sum(par))
    if mino == 0 or mino / len(par) > 0.06: continue
    m = 1 if sum(par) * 2 > len(par) else 0
    for x in rows:
        tgt = exc if x[4] != m else maj
        if x[4] != m: ne += 1
        else: nm += 1
        for name, f in preds.items():
            if f(*x[:4]): tgt[name] += 1
print('near-constant classes exceptions', ne, 'majority rows', nm)
for name in preds: print('%-28s exc %.3f  maj %.3f' % (name, exc[name] / ne, maj[name] / nm))
