import numpy as np, math, sympy, json
from lib7z import *
out = []
for h in [7, 11, 13]:
    for y in [0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0]:
        target = y*y*h**3  # p' ~ y^2 h^3
        ps = []; p = sympy.nextprime(int(target*0.9)) if target > 50 else sympy.nextprime(1)
        while len(ps) < 12 and p < target*1.15 + 60:
            if p != h and p > 2: ps.append(p)
            p = sympy.nextprime(p)
        for pp in ps:
            N = h*pp; v = vN(N); yy = math.sqrt(N)/h**2
            T, V0, chi, k, _, _ = T_and_parts(N)
            out.append((h, y, pp, N, N % 4, yy, T, float(v(1/yy))))
        print('h=%d y=%.2f done, %d primes' % (h, y, len(ps)), flush=True)
json.dump(out, open('d_curve.json', 'w'))
