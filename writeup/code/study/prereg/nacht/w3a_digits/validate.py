import sys, array
def mob(n):
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    return -r if m > 1 else r
def formula(n): return sum(mob(d) * 2 ** (n // d) for d in range(1, n + 1) if n % d == 0) // n
for line in open(sys.argv[1]):
    n, c = map(int, line.split())
    assert c == formula(n), (n, c)
print("counts OK", sys.argv[1])
for n in range(1, int(sys.argv[2]) + 1):
    a = array.array('b'); a.frombytes(open(f"data/mu{n:02d}.bin", "rb").read())
    assert sum(a) == (-2 if n == 1 else 0), n
print("mu sums OK")
