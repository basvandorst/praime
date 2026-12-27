"""Exact F_q arithmetic (q = p^e, e >= 1) as numpy tables, plus absolute trace.
Elements are ints 0..q-1 encoding coefficient vectors in base p (digit 0 = constant)."""
import numpy as np
from itertools import product

def _irreducible(p, e):
    if e == 1:
        return [0, 1]
    for coeffs in product(range(p), repeat=e):          # monic x^e + c_{e-1}x^{e-1}+...+c_0
        poly = list(coeffs) + [1]
        # irreducible iff no root-based factor of deg<=e/2; brute force: test divisibility
        if _has_factor(poly, p, e):
            continue
        return poly
    raise RuntimeError

def _polymulmod(a, b, mod, p):
    e = len(mod) - 1
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    for d in range(len(r) - 1, e - 1, -1):
        c = r[d]
        if c:
            r[d] = 0
            for j in range(e):
                r[d - e + j] = (r[d - e + j] - c * mod[j]) % p
    return (r[:e] + [0] * e)[:e]

def _has_factor(poly, p, e):
    # trial division by all monic polys of degree 1..e//2
    for d in range(1, e // 2 + 1):
        for coeffs in product(range(p), repeat=d):
            div = list(coeffs) + [1]
            r = list(poly)
            for k in range(len(r) - 1, d - 1, -1):
                c = r[k]
                if c:
                    for j in range(d + 1):
                        r[k - d + j] = (r[k - d + j] - c * div[j]) % p
            if all(x % p == 0 for x in r):
                return True
    return False

class Fq:
    def __init__(self, q):
        p, e = None, None
        for pp in range(2, q + 1):
            k, m = 0, q
            while m % pp == 0:
                m //= pp; k += 1
            if m == 1 and k >= 1:
                p, e = pp, k; break
        assert p is not None and p ** e == q, q
        self.q, self.p, self.e = q, p, e
        self.mod = _irreducible(p, e)
        vec = [self._tovec(x) for x in range(q)]
        self.ADD = np.zeros((q, q), dtype=np.int64)
        self.SUB = np.zeros((q, q), dtype=np.int64)
        self.MUL = np.zeros((q, q), dtype=np.int64)
        for x in range(q):
            for y in range(q):
                self.ADD[x, y] = self._fromvec([(a + b) % p for a, b in zip(vec[x], vec[y])])
                self.SUB[x, y] = self._fromvec([(a - b) % p for a, b in zip(vec[x], vec[y])])
                self.MUL[x, y] = self._fromvec(_polymulmod(vec[x], vec[y], self.mod, p))
        # absolute trace to F_p
        self.TR = np.zeros(q, dtype=np.int64)
        for x in range(q):
            s, cur = 0, x
            for _ in range(e):
                s = (s + self._tovec(cur)[0]) % p
                cur = self._pow(cur, p)
            self.TR[x] = s
        self.INV2 = self._inv(self._fromvec([2 % p] + [0] * (e - 1))) if p != 2 else None
    def _tovec(self, x):
        return [(x // self.p ** i) % self.p for i in range(self.e)]
    def _fromvec(self, v):
        return int(sum((c % self.p) * self.p ** i for i, c in enumerate(v)))
    def _pow(self, x, k):
        r = 1 if self.e == 1 else self._fromvec([1] + [0] * (self.e - 1))
        r = self._fromvec([1] + [0] * (self.e - 1))
        for _ in range(k):
            r = int(self.MUL[r, x])
        return r
    def _inv(self, x):
        for y in range(self.q):
            if self.MUL[x, y] == self._fromvec([1] + [0] * (self.e - 1)):
                return y
        raise ZeroDivisionError
    def one(self):
        return self._fromvec([1] + [0] * (self.e - 1))
    def two(self):
        return self._fromvec([2 % self.p] + [0] * (self.e - 1))
