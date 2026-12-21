import sys
sys.setrecursionlimit(10000)
def sigma_k(n, k):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d ** k
            if d * d != n: s += (n // d) ** k
        d += 1
    return s
LIM = 2505
E2_5 = [1] + [sigma_k(n, 1) % 5 for n in range(1, LIM)]
u = [0] * LIM; b = [2] + E2_5[1:]
for n in range(1, LIM):
    s = sum(b[k] * u[n - k] for k in range(1, n)) % 5
    u[n] = ((E2_5[n] - s) * 3) % 5
F5 = [u[5 * k + 1] for k in range((LIM - 1) // 5)]; L = len(F5)
P = [3] + [0] * (L - 1)
for m in range(1, L):
    for _ in range((m * m) % 5):
        for i in range(L - 1, m - 1, -1):
            P[i] = (P[i] - P[i - m]) % 5
G = [0] * L; G[0] = (F5[0] * 2) % 5
for n in range(1, L):
    s = sum(P[k] * G[n - k] for k in range(1, n + 1)) % 5
    G[n] = ((F5[n] - s) * 2) % 5
bad = [n for n in range(L) if n % 5 and G[n]]
G5 = [G[5 * j] for j in range(L // 5)]; LG = len(G5)
print("fouten buiten 5|n:", len(bad), "| G5 lengte:", LG)
print("G5:", G5)

def eta_pow(k, n):  # prod (1-q^m)^k mod 5, n termen
    A = [1] + [0]*(n-1)
    for m in range(1, n):
        for _ in range(k % 5):
            for i in range(n-1, m-1, -1):
                A[i] = (A[i] - A[i-m]) % 5
    return A
def mul(A, B, n):
    C = [0]*n
    for i, a in enumerate(A):
        if a:
            for j in range(n - i):
                C[i+j] = (C[i+j] + a*B[j]) % 5
    return C
def shift5(A, n):  # A(q^5)
    C = [0]*n
    for i, a in enumerate(A):
        if 5*i < n: C[5*i] = a
    return C
def norm(A):  # schaal zodat eerste niet-nul coef 1 is
    for a in A:
        if a:
            inv = pow(a, -1, 5); return [(x*inv) % 5 for x in A]
    return A
G5n = norm(G5)
hits = []
etas = {k: eta_pow(k, LG) for k in range(5)}
etas5 = {k: shift5(eta_pow(k, LG), LG) for k in range(5)}
# kandidaten: prod(1-q^m)^a * prod(1-q^5m)^b * E2(q)^c * F5(q)^d, a,b in 0..4, c,d in 0..4
E2s = E2_5[:LG]; F5s = F5[:LG]
pw = lambda A, e: (lambda r: r)([1]+[0]*(LG-1)) if e == 0 else None
def power(A, e):
    R = [1]+[0]*(LG-1)
    for _ in range(e): R = mul(R, A, LG)
    return R
E2p = [power(E2s, c) for c in range(5)]
F5p = [power(F5s, d) for d in range(5)]
for a in range(5):
  for bb in range(5):
    base = mul(etas[a], etas5[bb], LG)
    for c in range(5):
      bc = mul(base, E2p[c], LG)
      for d in range(5):
        cand = norm(mul(bc, F5p[d], LG))
        if cand == G5n: hits.append((a, bb, c, d))
print("matches G5 ~ prod(1-q^m)^a * prod(1-q^5m)^b * E2^c * F5^d (a,b,c,d):", hits)
# ODE-probe op G5 zelf: q G5' = G5 * (som c_k sigma_k) ?
S = {k: [0]+[sigma_k(n, k) % 5 for n in range(1, LG)] for k in (1, 3)}
# los op: q G' / G = ? als reeks
inv = [0]*LG; inv[0] = pow(G5n[0], -1, 5)
for n in range(1, LG):
    inv[n] = (-sum(G5n[k]*inv[n-k] for k in range(1, n+1)) * inv[0]) % 5
logder = mul([(n*G5n[n]) % 5 for n in range(LG)], inv, LG)
print("q*G5'/G5 mod 5 (eerste 30):", logder[:30])
print("sigma_1 mod 5          (eerste 30):", S[1][:30])
print("sigma_3 mod 5          (eerste 30):", S[3][:30])
# is logder een lineaire combinatie van sigma_1, sigma_3, sigma_1(q^5), sigma_3(q^5)?
import itertools
cands = {"s1": S[1], "s3": S[3], "s1(q^5)": shift5(S[1], LG), "s3(q^5)": shift5(S[3], LG)}
names = list(cands)
for coefs in itertools.product(range(5), repeat=len(names)):
    tot = [0]*LG
    for cf, nm in zip(coefs, names):
        if cf:
            for i in range(LG): tot[i] = (tot[i] + cf*cands[nm][i]) % 5
    if tot[1:] == logder[1:]:
        print("GEVONDEN: q G5'/G5 ==", " + ".join(f"{cf}*{nm}" for cf, nm in zip(coefs, names) if cf))
