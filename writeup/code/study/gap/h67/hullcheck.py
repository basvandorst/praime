import sys, math
from math import isqrt, gcd
N = int(sys.argv[1])
xmin = 2*round((2*N)**(1/3)) + 1  # code: C1*icbrt(2N)+1 with icbrt floor
def icbrt(n):
    r = round(n**(1/3))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r
xmin = 2*icbrt(2*N) + 1
A = isqrt(N)
pts = [(x, N//x) for x in range(xmin, A+1)]
# upper hull of points (x, floor(N/x)) (points under the curve), decreasing y: monotone chain
def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
hull = []
for p in pts:
    while len(hull) >= 2 and cross(hull[-2], hull[-1], p) <= 0: hull.pop()
    hull.append(p)
V = len(hull)
B = sum(gcd(hull[i+1][0]-hull[i][0], abs(hull[i+1][1]-hull[i][1])) for i in range(V-1))
cp = 0.69253
pred = cp * N**(1/3) * math.log(A/xmin)
print(f"N={N} xmin={xmin} A={A} vertices={V} edges={V-1} boundary_steps={B} steps/edge={B/(V-1):.3f} predV={pred:.0f} V/pred={V/pred:.4f}")
