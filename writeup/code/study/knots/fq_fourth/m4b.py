# Same as m4.py, int8 storage, row-wise jacobi, exact integer moments. Also writes a json row.
import sys, os, json, numpy as np
from fractions import Fraction as F
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); n = int(sys.argv[2]); ds = [int(x) for x in sys.argv[3].split(',')]
irr = irreducibles(n, q); I = len(irr)
for d in ds:
    S = []; D = []
    for g in squarefree_monics(d, q):
        row = [jacobi(f, g, q) for f in irr]; S.append(sum(row)); D.append(sum(1 for x in row if x))
    ng = len(S)
    M = [sum(s ** k for s in S) for k in (1, 2, 3, 4)]
    Q4 = sum(s ** 4 - 6 * s * s * Dg + 3 * Dg * Dg + 8 * s * s - 6 * Dg for s, Dg in zip(S, D)); Q2 = sum(s * s - Dg for s, Dg in zip(S, D))
    m = [F(x, ng) for x in M]; k4 = m[3] - 4 * m[2] * m[0] - 3 * m[1] ** 2 + 12 * m[1] * m[0] ** 2 - 6 * m[0] ** 4
    row = dict(q=q, n=n, d=d, ng=ng, I=I, M1=M[0], M2=M[1], M3=M[2], M4=M[3], Q2=Q2, Q4=Q4, kappa4=str(k4), kappa4_f=float(k4))
    print(json.dumps(row), flush=True)
    with open('rows.jsonl', 'a') as fh: fh.write(json.dumps(row) + '\n')
