import sys; sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = 5; n = 7; irr = irreducibles(n, q); I = len(irr); tot = 0; ng = 0
for g in squarefree_monics(3, q):
    v = [jacobi(f, g, q) for f in irr]; s = sum(v); tot += s * s - sum(1 for x in v if x); ng += 1
print('q=5 d=3: Pi(7,3) by slow enumeration =', tot, '#g =', ng, 'I_7 =', I)
