from lib import loadD
from gram import rank2, full
import sys
def gram(n):
    D = loadD(n); G = [0] * (n + 1)
    for u, b in enumerate(D):
        if b:
            P = full(n, u); x = P
            while x:
                i = (x & -x).bit_length() - 1; G[i] ^= P; x &= x - 1
    return G
if __name__ == '__main__':
    for n in map(int, sys.argv[1:]):
        G = gram(n)
        print('n', n, 'rank', rank2(G), 'weight', sum(bin(r).count('1') for r in G))
        for i in range(n + 1):
            print('  ', ''.join('#' if G[i] >> j & 1 else '.' for j in range(n + 1)))
