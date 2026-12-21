# Gevolg van Stelling 1 + 4:  q*F5(q^5) = u = 3*R(q^5)  =>  F5(q) = 3*B(q)/A(q) = 3*prod_{m≡±1}(1-q^m)/prod_{m≡±2}(1-q^m)
exec(open('g5_probe.py').read().split("def eta_pow")[0])   # levert F5 (500 termen), G5 (100 termen)
exec(open('g5_layer4.py').read().split("print(\"exponent")[0].split("LG = len(G5)")[1])  # niets; alleen mul
LG = 100
def prod_classes(expo, n):   # prod over m>=1 van (1-q^m)^{expo[m mod 5]} mod 5
    A = [1] + [0]*(n-1)
    for m in range(1, n):
        for _ in range(expo[m % 5] % 5):
            for i in range(n-1, m-1, -1): A[i] = (A[i] - A[i-m]) % 5
    return A
def inv_series(A, n):
    I = [0]*n; I[0] = pow(A[0], -1, 5)
    for k in range(1, n): I[k] = (-sum(A[j]*I[k-j] for j in range(1, k+1)) * I[0]) % 5
    return I
def mul(A, B, n):
    C = [0]*n
    for i, a in enumerate(A):
        if a:
            for j in range(n-i): C[i+j] = (C[i+j] + a*B[j]) % 5
    return C
n = 500
Bq = prod_classes({0:0, 1:1, 2:0, 3:0, 4:1}, n)   # prod_{m≡±1}(1-q^m)
Aq = prod_classes({0:0, 1:0, 2:1, 3:1, 4:0}, n)   # prod_{m≡±2}(1-q^m)
F5_closed = [(3*x) % 5 for x in mul(Bq, inv_series(Aq, n), n)]
print("F5 == 3*B/A = 3*prod_{±1}(1-q^m)/prod_{±2}(1-q^m) mod 5 (500 termen):", F5_closed == F5[:n])
# Voorspelde lagen uit deze gesloten vorm (via Frobenius (1-q^m)^5 = (1-q^{5m})):
G5_closed = inv_series(prod_classes({0:0,1:0,2:1,3:1,4:0}, LG), LG)          # prod_{±2}(1-q^m)^{-1}
H5_closed = inv_series(prod_classes({0:2,1:2,2:3,3:3,4:2}, 20), 20)          # prod(1-q^m)^{-2} * prod_{±2}(1-q^m)^{-1}
print("G5 == prod_{m≡±2}(1-q^m)^{-1} mod 5 (100 termen):", G5_closed == G5[:LG])
H5_found = [1, 2, 1, 3, 3, 4, 4, 2, 3, 0, 2, 1, 2, 4, 1, 3, 4, 2, 0, 1]
print("H5 == prod(1-q^m)^{-2} * prod_{m≡±2}(1-q^m)^{-1} mod 5 (20 termen):", H5_closed == H5_found)
