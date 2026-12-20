import sys

def isprime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True

x = int(sys.argv[1])
mode = sys.argv[2]
top = 2 * x + 2
P = [isprime(n) for n in range(top + 1)]
bad = 0
if mode == "short":
    H = int(sys.argv[3])
    got = {}
    for line in open(sys.argv[4]):
        if line.startswith("#"):
            continue
        h, a = map(int, line.split())
        got[h] = a
    for h in range(2, H + 1, 2):
        a = sum(1 for p in range(2, x + 1) if P[p] and P[p + h])
        if a != got[h]:
            bad += 1
            print("mismatch", h, a, got[h])
    print("short x=%d H=%d checked %d shifts, mismatches %d" % (x, H, H // 2, bad))
else:
    rows = []
    for line in open(sys.argv[3]):
        if line.startswith("#"):
            continue
        rows.append(tuple(map(int, line.split())))
    for h, ap, ab in rows:
        a1 = sum(1 for p in range(2, x + 1) if P[p] and P[p + h])
        a2 = sum(1 for p in range(2, x - h + 1) if P[p] and P[p + h])
        if (a1, a2) != (ap, ab):
            bad += 1
            if bad < 5:
                print("mismatch", h, a1, ap, a2, ab)
    print("full x=%d checked %d shifts, mismatches %d" % (x, len(rows), bad))
