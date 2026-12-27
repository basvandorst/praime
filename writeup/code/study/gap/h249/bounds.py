"""h249: check the elementary inequalities the two theorems rest on, then P6.
Exact integers for every divisor/floor computation."""
import json
from math import log, comb

OUT = {}

def d_table(N):
    d = [0] * (N + 1)
    for a in range(1, N + 1):
        for m in range(a, N + 1, a):
            d[m] += 1
    return d

NB = 200000
d = d_table(NB)
D = [0] * (NB + 1)
c = 0
for i in range(1, NB + 1):
    c += d[i]
    D[i] = c

# (a) Dirichlet's elementary bracket: D(M) in (M H_M - M, M H_M]
H = 0.0
bad_a = 0
checks = []
for M in range(1, NB + 1):
    H += 1.0 / M
    lo, hi = M * H - M, M * H
    if not (lo < D[M] <= hi + 1e-6):
        bad_a += 1
    if M in (10, 1000, 100000, NB):
        checks.append({'M': M, 'D': D[M], 'M*H_M': round(M * H, 2)})
OUT['dirichlet_bracket'] = {'failures': bad_a, 'tested': NB, 'samples': checks}

# (b) window bound  W <= Q ln N + 2Q + 2 sqrt(N)
rows = []
bad_b = 0
for Q in (8, 64, 512):
    mx = 0
    for A in range(0, NB - Q, max(1, (NB - Q) // 400)):
        w = sum(d[n] for n in range(A + 1, A + Q + 1))
        mx = max(mx, w)
    bound = Q * log(NB) + 2 * Q + 2 * NB ** .5
    rows.append({'Q': Q, 'max_window_sum': mx, 'bound': round(bound, 1),
                 'ratio': round(mx / bound, 4)})
    if mx > bound:
        bad_b += 1
OUT['window_bound'] = {'violations': bad_b, 'rows': rows}

# (c) Case J = 0 (all window sums constant along a class) forces N/Q <= e^2
#     check: the largest T for which D(tQ) = t*W can hold for t = 1..T
rows = []
for Q in (16, 128, 1024):
    W = D[Q]
    T = 1
    while (T + 1) * Q <= NB and D[(T + 1) * Q] == (T + 1) * W:
        T += 1
    rows.append({'Q': Q, 'W=D(Q)': W, 'largest_T_with_D(tQ)=tW': T,
                 'e^2': 7.389, 'N/Q': NB // Q})
OUT['constant_case'] = {'rows': rows,
                        'claim': 'T < e^2 = 7.389, so Q >= N/8'}

# (d) the degree-J growth threshold T >= J + 2^(J+1) J^2 B, with B the window bound
rows = []
for J in (1, 2, 3, 4):
    for Q in (16, 128):
        B = Q * log(NB) + 2 * Q + 2 * NB ** .5
        thr = J + 2 ** (J + 1) * J * J * B
        rows.append({'J': J, 'Q': Q, 'B': round(B, 1), 'T_threshold': round(thr, 1),
                     'T_available=N/Q': NB // Q,
                     'contradiction': NB // Q >= thr})
OUT['growth_threshold'] = rows

# ---------- P6, held out: run only now ----------
def sieve_pi(N):
    s = bytearray([1]) * N
    s[0:2] = b'\x00\x00'
    for p in range(2, int(N ** .5) + 1):
        if s[p]:
            s[p * p::p] = bytearray(len(s[p * p::p]))
    pi, cc = [0] * N, 0
    for i in range(N):
        cc += s[i]
        pi[i] = cc
    return pi

def multilinear(vals, n):
    cf = list(vals)
    for j in range(n):
        for S in range(1 << n):
            if S >> j & 1:
                cf[S] -= cf[S ^ (1 << j)]
    return cf

def bit(Y, j):
    return (Y >> j) - 2 * (Y >> (j + 1))

n = 10
N = 1 << n
pi = sieve_pi(N)
cf = multilinear(pi, n)
fails = 0
for Y in range(N):
    tot = 0
    for S in range(1 << n):
        if cf[S]:
            pr = 1
            for j in range(n):
                if S >> j & 1:
                    pr *= bit(Y, j)
                    if pr == 0:
                        break
            tot += cf[S] * pr
    if tot != pi[Y]:
        fails += 1
OUT['P6_multilinear_n10'] = {'failures': fails, 'tested': N,
                             'nonzero_monomials': sum(1 for x in cf if x)}

N5 = 40000
fit = []
for Q in range(1, 201):
    good = True
    for r in range(1, Q + 1):
        vals = [D[Y] for Y in range(r, N5, Q)]
        if len(vals) < 3:
            continue
        for i in range(len(vals) - 2):
            if vals[i + 2] - 2 * vals[i + 1] + vals[i] != 0:
                good = False
                break
        if not good:
            break
    if good:
        fit.append(Q)
OUT['P6_min_period_degree1'] = {'N': N5, 'periods_up_to_200_that_fit': fit,
                                'sqrt_N_over_logN': round(N5 ** .5 / log(N5), 2)}

print(json.dumps(OUT, indent=1))
json.dump(OUT, open('bounds.json', 'w'), indent=1)
