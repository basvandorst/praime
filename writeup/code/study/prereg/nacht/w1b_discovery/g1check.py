from gram2 import gram
import sys
def binom_odd(n, k): return k >= 0 and (k & ~n) == 0 and k <= n
def g1_pred(p):
    rows = [0] * (p + 1)
    def add(i, j): rows[i] ^= 1 << j
    for i in range(p + 1):
        for j in range(p + 1):
            if binom_odd(p, i) and binom_odd(p, j): add(i, j)
    for i in range(p + 1):
        if binom_odd(p, i): add(i, p - i)
    add(0, 0); add(p, p)
    return rows
def g2_pred(n, G8):
    k = n // 8
    rows = [0] * (n + 1)
    for i in range(9):
        for j in range(9):
            if G8[i] >> j & 1:
                for a in range(k):
                    b = k - 1 - a
                    rows[i + 8 * a] ^= 1 << (j + 8 * b)
    return rows
if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        if p % 8 == 0:
            print(p, 'G2', g2_pred(p, gram(8)) == gram(p))
        else:
            print(p, 'G1', g1_pred(p) == gram(p))
