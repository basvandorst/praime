import math, sys

def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

P = primes_upto(300000)
LP = math.log(P[-1])
tail2 = 1 / (P[-1] * LP)

def sing(pts):
    k = len(set(pts))
    lg = 0.0
    for p in P:
        nu = len({t % p for t in pts})
        if nu >= p:
            return 0.0
        lg += math.log1p(-nu / p) - k * math.log1p(-1 / p)
    lg -= (k * (k - 1) / 2) * tail2
    return math.exp(lg)

h = int(sys.argv[1])
K = int(sys.argv[2])
Sh = sing([0, h])
G = 0.0
out = {}
for k in range(1, K + 1):
    if k == h:
        continue
    r = sing([0, h, k, k + h]) / (Sh * Sh)
    G += r - 1
    out[k] = G
for line in open(sys.argv[3]):
    hh, kk, g, s = line.split()
    if int(hh) == h and int(kk) in out:
        print(kk, g, out[int(kk)], float(g) - out[int(kk)])
print("S", Sh)
