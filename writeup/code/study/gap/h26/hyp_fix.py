import math
def lower_hull_vertices(pts):
    def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lo = []
    for q in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], q) <= 0: lo.pop()
        lo.append(q)
    return len(lo)
for p in [10**6, 4*10**6, 10**8, 10**10]:
    A = math.isqrt(p)
    v = lower_hull_vertices([(a, p//a) for a in range(1, A+1)])
    # band only: a in (p^0.41, sqrt p]
    z = int(p**0.41)
    vb = lower_hull_vertices([(a, p//a) for a in range(z+1, A+1)])
    print("p=%.0e hyperbola lower-hull vertices full %d (c*p^(1/3) ln sqrt p, c=%.2f); band %d (c*(2p)^(1/3) ln(A/z), c=%.2f)" % (
        p, v, v/(p**(1/3)*math.log(math.sqrt(p))), vb, vb/((2*p)**(1/3)*math.log(A/z))))
