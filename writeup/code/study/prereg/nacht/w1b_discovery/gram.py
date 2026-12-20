from lib import loadD
import sys
def full(n, u): return (1 << n) ^ 3 ^ (u << 1) ^ (u << 2)
def rank2(rows):
    rows = [r for r in rows]; r = 0; nb = max(rows).bit_length() if rows else 0
    for bit in range(nb - 1, -1, -1):
        piv = None
        for i in range(r, len(rows)):
            if rows[i] >> bit & 1: piv = i; break
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> bit & 1: rows[i] ^= rows[r]
        r += 1
    return r
def _main():
  for n in range(4, int(sys.argv[1]) + 1):
      D = loadD(n)
      G = [0] * (n + 1)
      for u, b in enumerate(D):
          if b:
              P = full(n, u)
              x = P
              while x:
                  i = (x & -x).bit_length() - 1
                  G[i] ^= P
                  x &= x - 1
      print(n, 'rank', rank2(G), 'of', n + 1, ' rows:', ' '.join(format(G[i], '0%db' % (n + 1))[::-1] for i in range(n + 1)), flush=True)
  
if __name__ == '__main__':
    _main()
