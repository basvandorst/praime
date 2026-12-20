from gram2 import gram
from gram import rank2
import sys
for n in map(int, sys.argv[1:]):
    G = gram(n)
    sig = 0
    for i in range(n + 1):
        if G[i] >> i & 1: sig |= 1 << i
    H = [G[i] ^ (sig if sig >> i & 1 else 0) for i in range(n + 1)]
    w = sum(bin(r).count('1') for r in H)
    print('n', n, 'H=G+ss^T rank', rank2(H), 'weight', w)
    for i in range(n + 1):
        print('  ', ''.join('#' if H[i] >> j & 1 else '.' for j in range(n + 1)))
