"""Round 1: Harvey's N^(1/5) factoring (Lehman combinations + BSGS with gcd collisions),
Pollard-Strassen for small p, and Pollard's s-BSGS baseline.  Search uses N only.

Counters ('elements'): every ring element produced in Z/NZ that the method needs
(baby steps, giant steps, one modexp per Lehman pair counted as 1 pair,
evaluation points).  Polynomial work (product tree, multipoint evaluation) is
done by flint and reported as wall time.
"""
import math, random, time, sys
from math import gcd, isqrt
import flint

# ---------------- own Miller-Rabin -----------------
_B = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)   # deterministic below 3.3e24

def is_prime(n):
    if n < 2:
        return False
    for p in _B:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in _B:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def rand_prime(lo, hi, rng):
    while True:
        c = rng.randrange(lo, hi) | 1
        if is_prime(c):
            return c

# ---------------- polynomial helpers ---------------
def poly_from_roots(F, roots):
    level = [F([-r, 1]) for r in roots]
    while len(level) > 1:
        nxt = [level[i] * level[i + 1] for i in range(0, len(level) - 1, 2)]
        if len(level) % 2:
            nxt.append(level[-1])
        level = nxt
    return level[0]

def eval_many(f, pts, chunk):
    for k in range(0, len(pts), chunk):
        yield k, [int(v) for v in f.multipoint_evaluate(pts[k:k + chunk])]

# ---------------- Pollard-Strassen up to B ----------
def strassen(N, B, cnt):
    """Find a prime factor <= B, or None.  f(X) = prod_{i=1..m}(X+i) at X = 0, m, 2m, ..."""
    m = isqrt(B) + 1
    F = flint.fmpz_mod_poly_ctx(N)
    f = poly_from_roots(F, [(-i) % N for i in range(1, m + 1)])
    pts = list(range(0, B + 1, m))
    cnt['strassen_points'] += len(pts) + m
    for k, vals in eval_many(f, pts, 4 * m):
        for t, v in enumerate(vals):
            g = gcd(v, N)
            if g > 1:
                base = pts[k + t]
                for i in range(1, m + 1):
                    if N % (base + i) == 0:
                        return base + i
    return None

# ---------------- Harvey / Lehman BSGS --------------
ORIENT = False
def coprime_pairs(r):
    out = []
    for a in range(1, r + 1):
        for b in range(1, r // a + 1):
            if ORIENT and b < a:
                continue
            if gcd(a, b) == 1:
                out.append((a, b))
    return out

def harvey(N, r, m, alpha, cnt):
    F = flint.fmpz_mod_poly_ctx(N)
    babies = [1] * m
    acc = 1
    for i in range(1, m):
        babies[i] = babies[i - 1] * alpha % N
        acc = acc * (babies[i] - 1) % N
    cnt['baby'] += m
    g = gcd(acc, N)
    if 1 < g < N:
        return g, 'small order'
    if g == N:
        return None, 'order < m, change alpha'
    f = poly_from_roots(F, babies)
    gstep = pow(alpha, -m, N)
    sqN = math.isqrt(N)
    pts, meta = [], []
    for a, b in coprime_pairs(r):
        x0 = isqrt(4 * a * b * N)
        if x0 * x0 < 4 * a * b * N:
            x0 += 1
        w = int(sqN / (4 * r * math.sqrt(a * b))) + 1
        J = -(-w // m)
        v = pow(alpha, a * N + b - x0, N)
        cnt['pairs'] += 1
        for j in range(J):
            pts.append(v); meta.append((a, b, x0, j))
            v = v * gstep % N
    cnt['giant'] += len(pts)
    index = None
    for k, vals in eval_many(f, pts, max(m, 4096)):
        prod = 1
        for v in vals:
            prod = prod * v % N
        if gcd(prod, N) == 1:
            continue
        for t, val in enumerate(vals):
            g = gcd(val, N)
            if 1 < g < N:
                return g, 'collision mod one prime'
            if g == N:                      # collision mod N: recover x = aq + bp
                if index is None:
                    index = {bv: i for i, bv in enumerate(babies)}
                a, b, x0, j = meta[k + t]
                i = index.get(pts[k + t])
                if i is None:
                    continue
                x = x0 + i + j * m
                d = x * x - 4 * a * b * N
                if d >= 0 and isqrt(d) ** 2 == d:
                    z = (x + isqrt(d)) // 2
                    g2 = gcd(z, N)
                    if 1 < g2 < N:
                        return g2, f'collision mod N at (a,b)=({a},{b})'
    return None, 'no collision'

def factor_harvey(N, c=1.0, alpha=2, cm=None):
    cnt = dict(baby=0, giant=0, pairs=0, strassen_points=0)
    r = max(1, round(c * N ** 0.2))
    m = r if cm is None else max(2, round(cm * N ** 0.2))
    B = isqrt(N // r) + 1
    t0 = time.time()
    p = strassen(N, B, cnt)
    how = 'strassen'
    if p is None:
        while True:
            p, how = harvey(N, r, m, alpha, cnt)
            if how.startswith('order'):
                alpha += 1; continue
            break
    cnt['time'] = time.time() - t0
    cnt['r'] = r
    return p, how, cnt

# ---------------- Pollard s-BSGS baseline (hash) ------
def pollard_s(N, alpha=2, budget=10 ** 8):
    """Find s = p+q from alpha^(N+1) = alpha^s, s >= 2 sqrt N; doubling windows."""
    T = pow(alpha, N + 1, N)
    lo = isqrt(N) * 2
    W, steps = 64, 0
    while steps < budget:
        B = isqrt(W) + 1
        table, v = {}, pow(alpha, lo, N)
        for i in range(B):
            table.setdefault(v, i); v = v * alpha % N
        steps += B
        gB = pow(alpha, -B, N)
        y = T
        for j in range(W // B + 1):
            i = table.get(y)
            if i is not None:
                s = lo + i + j * B
                d = s * s - 4 * N
                if d >= 0 and isqrt(d) ** 2 == d:
                    return (s - isqrt(d)) // 2, steps + j + 1
            y = y * gB % N
        steps += W // B + 1
        lo += W; W *= 4
    return None, steps

# ---------------- experiment --------------------------
def make_N(digits, kind, rng):
    lo, hi = 10 ** (digits - 1), 10 ** digits
    while True:
        if kind == 'balanced':
            h = digits / 2
            p = rand_prime(int(10 ** (h - 0.5)), int(10 ** h), rng)
            q = rand_prime(int(10 ** (h - 0.5)), int(10 ** h), rng)
        else:                      # p ~ N^0.42 (just inside Lehman's range), or N^0.3 (Strassen)
            e = 0.42 if kind == 'unbal' else 0.30
            p = rand_prime(int(10 ** (digits * e - 0.2)), int(10 ** (digits * e)), rng)
            q = rand_prime(lo // p + 1, hi // p, rng)
        if p != q and lo <= p * q < hi:
            return min(p, q) * max(p, q)

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    digs = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [10, 12, 14, 16, 18, 20]
    kinds = sys.argv[3].split(',') if len(sys.argv) > 3 else ['balanced', 'unbal', 'small']
    reps = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    print('digits kind      N                          p_found        how                         '
          'H_elem/N^.2  strassen  baby  giant  pairs  t_H   | S_steps/N^.25  t_S')
    for D in digs:
        for kind in kinds:
            for _ in range(reps):
                N = make_N(D, kind, rng)
                p, how, cnt = factor_harvey(N, c=0.25, cm=2)
                print("#CASE", N, p, flush=True)
                el = cnt['baby'] + cnt['giant'] + cnt['pairs'] + cnt['strassen_points']
                ok = p is not None and N % p == 0 and 1 < p < N
                if kind != 'small' and D <= 20:
                    t1 = time.time(); ps, st = pollard_s(N); ts = time.time() - t1
                    sp = f'{st / N ** 0.25:9.2f}  {ts:6.2f}'
                else:
                    sp = '        -       -'
                print(f'{D:5d}  {kind:8s}  {N:<25d}  {str(p):<13s}  {how[:26]:26s}  '
                      f'{el / N ** 0.2:9.2f}  {cnt["strassen_points"]:7d} {cnt["baby"]:6d} '
                      f'{cnt["giant"]:6d} {cnt["pairs"]:6d} {cnt["time"]:5.2f}  | {sp}  {"OK" if ok else "FAIL"}',
                      flush=True)
