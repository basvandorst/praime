exec(open('g5_probe.py').read().split("def eta_pow")[0])  # hergebruik: levert G5 (100 termen)
LG = len(G5)
def mul(A, B, n):
    C = [0]*n
    for i, a in enumerate(A):
        if a:
            for j in range(n - i): C[i+j] = (C[i+j] + a*B[j]) % 5
    return C
# Voorspelling uit q G5'/G5 == 3*sigma_1 + 2*sigma_3:  G5 = prod_m (1-q^m)^{-(3+2m^2) mod 5} * H(q^5)
Q = [1] + [0]*(LG-1)
for m in range(1, LG):
    e = (-(3 + 2*m*m)) % 5
    for _ in range(e):
        for i in range(LG-1, m-1, -1): Q[i] = (Q[i] - Q[i-m]) % 5
print("exponent -(3+2m^2) mod 5 per m mod 5:", [(-(3+2*r*r)) % 5 for r in range(5)])
# H = G5 / Q
H = [0]*LG; H[0] = (G5[0] * pow(Q[0], -1, 5)) % 5
for n in range(1, LG):
    s = sum(Q[k]*H[n-k] for k in range(1, n+1)) % 5
    H[n] = ((G5[n] - s) * pow(Q[0], -1, 5)) % 5
bad = [n for n in range(LG) if n % 5 and H[n]]
H5 = [H[5*j] for j in range(LG//5)]
print("H fouten buiten 5|n:", len(bad))
print("LAAG 4: H_5(q) mod 5 (20 termen):", H5)
