# Enumerate integer multiplicity vectors (m_1..m_K), |m_e| <= B, such that
# prod_e (1 - T^e)^(-m_e) mod M is an admissible prime-detector local factor:
#   M = 4: coeff(T) = 2 mod 4, all coeff(T^k), k>=1, even.
#   M = 9: coeff(T) in {3,6} mod 9, all coeff(T^k), k>=1, in {0,3,6}.
import itertools, sys
from math import comb
K = int(sys.argv[1]) if len(sys.argv) > 1 else 6
B = int(sys.argv[2]) if len(sys.argv) > 2 else 4

def series_pow(e, m, K):
    # (1 - T^e)^(-m) up to T^K, exact integers. For m >= 0: sum_j C(m+j-1, j) T^{ej}.
    # For m < 0: (1 - T^e)^{|m|} = sum_j (-1)^j C(|m|, j) T^{ej}.
    c = [0]*(K+1)
    if m >= 0:
        j = 0
        while e*j <= K:
            c[e*j] = comb(m+j-1, j) if m > 0 else (1 if j == 0 else 0)
            j += 1
    else:
        n = -m; j = 0
        while e*j <= K and j <= n:
            c[e*j] = (-1)**j * comb(n, j); j += 1
    return c

def mul(a, b, K):
    c = [0]*(K+1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j in range(K+1-i):
            c[i+j] += x*b[j]
    return c

POW = {(e, m): series_pow(e, m, K) for e in range(1, K+1) for m in range(-B, B+1)}

def admissible(F, M):
    if M == 4:
        if F[1] % 4 != 2: return False
        return all(F[k] % 2 == 0 for k in range(1, K+1))
    if M == 9:
        if F[1] % 9 not in (3, 6): return False
        return all(F[k] % 3 == 0 for k in range(1, K+1))

for M in (4, 9):
    sols = []
    for ms in itertools.product(range(-B, B+1), repeat=K):
        F = [1] + [0]*K
        for e, m in enumerate(ms, 1):
            if m: F = mul(F, POW[(e, m)], K)
        if admissible(F, M):
            sols.append((ms, tuple(x % M for x in F)))
    print(f"M={M}: {len(sols)} admissible vectors with K={K}, |m_e|<={B}")
    m1s = sorted(set(s[0][0] for s in sols)); print("  m_1 values:", m1s)
    m2zero = [s for s in sols if s[0][1] == 0]
    print(f"  with m_2 = 0: {len(m2zero)}")
    for s in m2zero[:12]:
        ms = s[0]; first = next((e for e in range(2, K+1) if ms[e-1] != 0), None)
        print("   ", ms, "F mod M:", s[1], "smallest e>=2 with m_e!=0:", first)
    # minimal |m_1| among m_2 = 0
    if m2zero: print("  min |m_1| with m_2=0:", min(abs(s[0][0]) for s in m2zero))
    # parity check of m_2 for M=4
    if M == 4: print("  all m_2 odd?", all(s[0][1] % 2 == 1 for s in sols))
    if M == 9:
        ok = [s for s in sols if abs(s[0][0]) <= 2]
        print("  solutions with |m_1| <= 2:", len(ok))
