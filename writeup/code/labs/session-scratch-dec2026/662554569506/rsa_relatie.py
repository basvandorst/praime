from math import isqrt
import time

# (A) De E2-coefficient sigma_1(N) bevat de factorisatie van N = p*q
p, q = 10007, 10009; N = p*q
sigma = 1 + p + q + N                      # sigma_1(pq) = (1+p)(1+q)
s = sigma - N - 1                           # = p + q
d = isqrt(s*s - 4*N)                        # discriminant van x^2 - s x + N
print("(A) N =", N, "| sigma_1(N) =", sigma, "| p+q =", s, "| wortels:", (s-d)//2, (s+d)//2)

# (B) Jouw Stelling-1-recursie geeft sigma_1(n) mod 5 voor n !≡ 1 (mod 5)
#     UIT de kleinere coefficienten -- dus ook sigma_1(N) mod 5 -> (p+q) mod 5.
def sigma1_mod5_via_recursie(N):
    # u_n = 3*(E2_n - sum b_k u_{n-k});  voor n !≡ 1 (mod 5) moet u_n = 0, dus
    # E2_n ≡ sum_{k=1}^{n-1} b_k u_{n-k}   met b_k = E2_k (k>=1), b_0 = 2
    E2 = [1] + [0]*N; u = [0]*(N+1)
    for n in range(1, N+1):
        s = sum(E2[k]*u[n-k] for k in range(1, n)) % 5
        if n % 5 == 1:
            # hier is sigma_1 NIET bepaald door de recursie: we moeten hem echt uitrekenen
            E2[n] = sum(d for d in range(1, n+1) if n % d == 0) % 5
            u[n] = ((E2[n] - s) * 3) % 5
        else:
            E2[n] = s          # afgedwongen door u_n = 0
            u[n] = 0
    return E2[N]

for (p, q) in [(53, 59), (71, 73), (101, 103)]:
    N = p*q
    assert N % 5 != 1, "voor N ≡ 1 (mod 5) legt de recursie niets op"
    t = time.time(); m5 = sigma1_mod5_via_recursie(N); dt = time.time() - t
    print(f"(B) N = {N} = {p}*{q}: sigma_1(N) mod 5 via recursie = {m5}, "
          f"echt = {(1+p+q+N) % 5}, dus (p+q) mod 5 = {(m5 - 1 - N) % 5} (waar: {(p+q) % 5}) "
          f"| kosten O(N^2): {dt:.2f}s")
