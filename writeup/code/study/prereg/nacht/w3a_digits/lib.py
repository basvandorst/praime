import array
from math import comb
def irr(n):
    a = array.array('I'); a.frombytes(open(f"data/irr{n:02d}.bin", "rb").read()); return a
def mu(n):
    a = array.array('b'); a.frombytes(open(f"data/mu{n:02d}.bin", "rb").read()); return a
def wt(x): return bin(x).count('1')
def b11(x): return bin(x & (x >> 1)).count('1')
def base_w(n):
    return {k + 2: comb(n - 1, k) / 2 ** (n - 2) for k in range(1, n, 2)}
