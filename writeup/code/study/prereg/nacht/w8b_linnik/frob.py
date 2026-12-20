import sys
from ss import irr_list, pmod
def pmul(a, b):
    x = 0
    while b:
        if b & 1: x ^= a
        a <<= 1; b >>= 1
    return x
K = int(sys.argv[2]); D = int(sys.argv[1])
IR = irr_list(K)
ms = [p for p in IR[D]][:6]
for m in ms:
    Phi = 2 ** D - 1
    line = []
    for k in range(D, K + 1):
        N = [0] * (1 << D)
        for P in IR[k]:
            N[pmod(P, m)] += 1
        agree = sum(1 for a in range(1, 1 << D) if N[a] % 2 == N[pmod(pmul(a, a), m)] % 2)
        same = sum(1 for a in range(1, 1 << D) if N[a] == N[pmod(pmul(a, a), m)])
        odd = sum(N[a] % 2 for a in range(1, 1 << D))
        line.append(f"k{k}:par{agree}/{Phi} eq{same} odd{odd}")
    print(m, ' '.join(line))
