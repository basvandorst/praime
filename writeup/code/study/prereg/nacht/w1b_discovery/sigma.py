from lib import *
def full(n, u):
    return (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
for n in range(4, 22):
    D = loadD(n); s = 0; I = 0
    for u, b in enumerate(D):
        if b:
            s ^= full(n, u); I += 1
    bits = [i for i in range(n + 1) if s >> i & 1]
    print(n, I, I % 2, bits)
