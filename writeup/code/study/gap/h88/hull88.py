# gapH88 referee: own streaming upper hull of {(x, N//x)}, Lemma B2 ratio k q sqrt(N)/x2^(3/2), B, V, k_max.
import sys, json
from math import isqrt, gcd, sqrt

def icbrt(n):
    r = round(n ** (1 / 3))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def run(N):
    xmin = 2 * icbrt(2 * N) + 1; A = isqrt(N)
    X = []; Y = []
    for x in range(xmin, A + 1):
        y = N // x
        while len(X) >= 2 and (X[-1] - X[-2]) * (y - Y[-2]) - (Y[-1] - Y[-2]) * (x - X[-2]) <= 0:
            X.pop(); Y.pop()
        X.append(x); Y.append(y)
    V = len(X); B = 0; rmax = 0.0; arg = None; kmax = 0; longsteps = 0
    for i in range(V - 1):
        dx = X[i + 1] - X[i]; dy = Y[i] - Y[i + 1]
        k = gcd(dx, dy); q = dx // k; B += k; kmax = max(kmax, k)
        if k >= 2:
            r = k * q * sqrt(N) / X[i + 1] ** 1.5 * sqrt(1 - 1 / k**2)
            if r > rmax: rmax = r; arg = (X[i], X[i + 1], k, q)
    return dict(N=N, V=V, B=B, kmax=kmax, ratio_max_with_factor=rmax, arg=arg, B_over_N13=B / N ** (1/3), ln_A_z=sqrt(0) + __import__('math').log(A / xmin))

if __name__ == '__main__':
    for a in sys.argv[1:]:
        r = run(int(float(a))); print(json.dumps(r), flush=True)
