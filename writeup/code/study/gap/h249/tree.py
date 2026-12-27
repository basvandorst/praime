"""h249 / idea 25: depth-restricted computation trees with floor.
Exact integers only. Tests P1-P5 of PREDICTION.txt."""
import json
from fractions import Fraction

OUT = {}

# ---------- P1: depth-one programs are quasi-polynomials ----------
def f_test(Y):
    return (Y // 3) ** 2 + Y * (Y // 4)

def nonzero_diffs(f, Q, order, hi):
    """count classes mod Q where the `order`-th finite difference along the
    class is not identically zero, over Y in [0,hi)."""
    bad = 0
    worst = []
    for r in range(Q):
        vals = [f(r + t * Q) for t in range((hi - r + Q - 1) // Q)]
        if len(vals) < order + 1:
            continue
        v = vals
        for _ in range(order):
            v = [v[i + 1] - v[i] for i in range(len(v) - 1)]
        nz = [x for x in v if x != 0]
        if nz:
            bad += 1
            worst.append((r, nz[0]))
    return bad, worst[:3]

OUT['P1'] = {}
for Q in (12, 6, 4):
    bad, worst = nonzero_diffs(f_test, Q, 3, 1200)
    OUT['P1'][f'Q={Q}'] = {'classes_with_nonzero_3rd_diff': bad, 'examples': worst}

# ---------- P2: bit extraction is a depth-one construct ----------
def bit(Y, j):
    return (Y >> j) - 2 * (Y >> (j + 1))     # floor(Y/2^j) - 2 floor(Y/2^(j+1))

OUT['P2'] = {}
for n in (8, 12):
    fails = 0
    for Y in range(0, 1 << n):
        for j in range(n):
            b = bit(Y, j)
            if b not in (0, 1) or b != ((Y >> j) & 1):
                fails += 1
    OUT['P2'][f'n={n}'] = {'failures': fails, 'tested': (1 << n) * n}

# ---------- P3/P4: the collapse - multilinear extension at depth one ----------
def sieve_pi(N):
    s = bytearray([1]) * N
    s[0:2] = b'\x00\x00'
    for p in range(2, int(N ** .5) + 1):
        if s[p]:
            s[p * p::p] = bytearray(len(s[p * p::p]))
    pi, c = [0] * N, 0
    for i in range(N):
        c += s[i]
        pi[i] = c
    return pi

def divisor_summatory(N):
    """D(Y) = sum_{n<=Y} d(n), exact, by counting divisors."""
    d = [0] * N
    for a in range(1, N):
        for m in range(a, N, a):
            d[m] += 1
    D, c = [0] * N, 0
    for i in range(N):
        c += d[i]
        D[i] = c
    return D

def multilinear(vals, n):
    """Moebius (zeta^-1) transform: coefficients of the multilinear extension."""
    c = list(vals)
    for j in range(n):
        for S in range(1 << n):
            if S >> j & 1:
                c[S] -= c[S ^ (1 << j)]
    return c

def eval_multilinear(c, Y, n):
    tot = 0
    for S in range(1 << n):
        if c[S]:
            prod = 1
            for j in range(n):
                if S >> j & 1:
                    prod *= bit(Y, j)
                    if prod == 0:
                        break
            tot += c[S] * prod
    return tot

OUT['P3'] = {}
for name, maker in (('pi', sieve_pi), ('D', divisor_summatory)):
    n = 8
    N = 1 << n
    target = maker(N)
    c = multilinear(target, n)
    fails = sum(1 for Y in range(N) if eval_multilinear(c, Y, n) != target[Y])
    OUT['P3'][name] = {'n': n, 'failures': fails, 'tested': N,
                       'monomials_nonzero': sum(1 for x in c if x),
                       'monomials_bound': N, 'gates': n + 1,
                       'outer_degree_bound': n}

from math import gcd
Q = 1
for j in range(9):
    Q = Q * (1 << j) // gcd(Q, 1 << j)
OUT['P4'] = {'n': 8, 'lcm_of_denominators': Q, 'N': 1 << 8, 'equal': Q == (1 << 8)}

# ---------- P5: no small-period degree-<=1 quasi-polynomial fits D ----------
def min_period_degree1(D, N, Qmax):
    """smallest Q <= Qmax whose classes all carry vanishing 2nd differences."""
    ok = []
    for Q in range(1, Qmax + 1):
        good = True
        for r in range(1, Q + 1):
            vals = [D[Y] for Y in range(r, N, Q)]
            if len(vals) < 3:
                continue
            for i in range(len(vals) - 2):
                if vals[i + 2] - 2 * vals[i + 1] + vals[i] != 0:
                    good = False
                    break
            if not good:
                break
        if good:
            ok.append(Q)
    return ok

N5 = 10000
D5 = divisor_summatory(N5 + 1)
fits50 = min_period_degree1(D5, N5, 50)
fits200 = min_period_degree1(D5, N5, 200)
OUT['P5'] = {'N': N5, 'sqrtN_over_2': int(N5 ** .5) // 2,
             'periods_that_fit_up_to_50': fits50,
             'periods_that_fit_up_to_200': fits200}

# ---------- tie to the project: the hull identity, exact ----------
def D_hull(Y):
    r = int(Y ** .5)
    while (r + 1) * (r + 1) <= Y:
        r += 1
    while r * r > Y:
        r -= 1
    return 2 * sum(Y // x for x in range(1, r + 1)) - r * r

OUT['hull_identity'] = {'failures': sum(1 for Y in range(1, 2000)
                                        if D_hull(Y) != D5[Y]), 'tested': 1999}

# ---------- d(n) >= 2 for n >= 2, d(1) = 1 (used in the proof) ----------
dvals = [0] * 5000
for a in range(1, 5000):
    for m in range(a, 5000, a):
        dvals[m] += 1
OUT['d_facts'] = {'d(1)': dvals[1],
                  'min_d_n_ge_2': min(dvals[2:]),
                  'max_d_over_2sqrtn': max(dvals[n] / (2 * n ** .5) for n in range(2, 5000))}

print(json.dumps(OUT, indent=1))
json.dump(OUT, open('tree.json', 'w'), indent=1)
