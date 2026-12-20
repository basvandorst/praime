import random
from fractions import Fraction as Fr

class W:
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): o = o if isinstance(o, W) else W(o); return W(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return W(-s.a, -s.b)
    def __sub__(s, o): return s + (-(o if isinstance(o, W) else W(o)))
    def __rsub__(s, o): return W(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, W) else W(o)
        return W(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a - s.b * o.b)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - s.a * s.b + s.b * s.b
        return W((s.a - s.b) / n, -s.b / n)
    def __truediv__(s, o): return s * (o if isinstance(o, W) else W(o)).inv()
    def iszero(s): return s.a == 0 and s.b == 0

def det(M):
    M = [row[:] for row in M]; n = len(M); s = W(1)
    for c in range(n):
        p = next((r for r in range(c, n) if not M[r][c].iszero()), None)
        if p is None: return W(0)
        if p != c: M[c], M[p] = M[p], M[c]; s = -s
        s = s * M[c][c]
        for r in range(c + 1, n):
            if M[r][c].iszero(): continue
            f = M[r][c] / M[c][c]
            for k in range(c, n): M[r][k] = M[r][k] - f * M[c][k]
    return s

def res(A, B):
    m, n = len(A) - 1, len(B) - 1; Z = W(0); S = []
    for i in range(n): S.append([Z] * i + A[::-1] + [Z] * (n - 1 - i))
    for i in range(m): S.append([Z] * i + B[::-1] + [Z] * (m - 1 - i))
    return det(S)

def interp(xs, ys):
    n = len(xs); coef = [W(0)] * n
    for i in range(n):
        num = [W(1)]; den = Fr(1)
        for j in range(n):
            if j == i: continue
            num = [W(0)] + num
            for k in range(len(num) - 1): num[k] = num[k] - xs[j] * num[k + 1]
            den *= xs[i] - xs[j]
        for k in range(n): coef[k] = coef[k] + ys[i] * num[k] * W(Fr(1) / den)
    return coef

LIFT = [W(0), W(1), W(0, 1), W(-1, -1)]
def red(x):
    assert x.a.denominator == 1 and x.b.denominator == 1
    return (int(x.a) & 1) | ((int(x.b) & 1) << 1)

def beta_coeffs(co):
    d = len(co) - 1
    L = [LIFT[c] for c in co]
    xs = list(range(5, 2 * d + 8)); dm = []; dp = []
    for a in xs:
        F = L[:]; F[0] = F[0] - a
        if F[0].iszero(): raise ValueError
        Fp = [F[i] * i for i in range(1, d + 1)]
        Fm = [F[i] * ((-1) ** i) for i in range(d + 1)]
        lc = F[d]
        dm.append(res(F, Fp) * ((-1) ** (d * (d - 1) // 2)))
        dp.append(res(F, Fm) / (W(2 ** d) * F[0]))
    cm = interp(xs, dm); cp = interp(xs, dp)
    for c in cm[d:] + cp[d:]: assert c.iszero()
    N = []
    for u, v in zip(cm[:d], cp[:d]):
        df = u - v
        assert df.a.denominator == 1 and df.b.denominator == 1 and int(df.a) % 4 == 0 and int(df.b) % 4 == 0
        N.append(red(W(df.a / 4, df.b / 4)))
    D = [red(v) for v in cp[:d]]
    return N, D

random.seed(44)
out = 0
for d in (4, 6, 8, 10):
    for _ in range(5):
        co = [random.randrange(4) for _ in range(d + 1)]
        co[d] = 1; co[1] = random.randrange(1, 4)
        for i in range(3, d, 2): co[i] = 0
        N, D = beta_coeffs(co)
        Dnz = [i for i, c in enumerate(D) if c]
        Nnz = [i for i, c in enumerate(N) if c]
        ok = Dnz == [0] and (not Nnz or max(Nnz) <= 1)
        out += not ok
        print("q=4 d=%d L coeffs(F4 codes, low->high)=%s  numerator coeffs=%s denominator coeffs=%s  affine=%s" % (d, co, N, D, ok))
print("F4, L' const: L with non-affine beta:", out)
