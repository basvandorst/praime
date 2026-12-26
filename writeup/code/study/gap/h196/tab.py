import sys, random, itertools, numpy as np
sys.path.insert(0,'.')
from tilt import polydivmod, polymul, monics, top, e
# loop 1210: sub-sums T_ab(Y) = sum_{x: slow class (a,b)} psi(Y/x) at d = n, and bentness check of theta(b) = [s^{n+1}] 1/B
for p, n2 in [(3,8),(3,10),(5,6),(5,8)]:
    n = n2//2
    rng = random.Random(3)
    for trial in range(2):
        Y = [rng.randrange(p) for _ in range(n2)] + [1]
        T = np.zeros((p,p), complex)
        for x in monics(p, n):
            _, r2 = polydivmod(Y, polymul(x,x,p), p)
            r1, r0 = polydivmod(r2, x, p)
            T[top(r1,n,0), top(r1,n,1)] += e(top(r0,n,0), p)
        mods = np.round(np.abs(T)**2 / p**n, 4)
        print(f"p={p} n={n} |T_ab|^2/q^n:", mods.flatten().tolist(), " sum|T|^2/q^n=", round(float((np.abs(T)**2).sum()/p**n),3))
# bent test for theta(b) = coefficient of s^{n+1} in 1/B, B = 1 + b_1 s + ... + b_n s^n, odd p
def inv_coeffs(b, p, N):
    # 1/B mod s^(N+1); b = [b_1..b_n]
    B = [1] + list(b)
    c = [1] + [0]*N
    for k in range(1, N+1):
        s = 0
        for j in range(1, min(k, len(B)-1)+1):
            s += B[j]*c[k-j]
        c[k] = (-s) % p
    return c
for p, n in [(3,3),(3,4),(3,5),(3,6),(5,3),(5,4),(7,3),(7,4),(2,4),(2,5),(2,6)]:
    vals = np.zeros([p]*n, dtype=np.int64)
    for b in itertools.product(range(p), repeat=n):
        vals[b] = inv_coeffs(b, p, n+1)[n+1]
    f = np.exp(2j*np.pi*vals/p)
    W = np.fft.fftn(f)                      # Walsh-Hadamard transform over F_p^n
    m = np.abs(W)**2 / p**n
    print(f"theta=[s^{n+1}]1/B, p={p} n={n}: |W|^2/q^n min={m.min():.4f} max={m.max():.4f}  bent={np.allclose(m,1)}")
