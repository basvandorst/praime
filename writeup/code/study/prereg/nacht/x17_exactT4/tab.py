exec(open('design.py').read().split("print('exact'")[0])
import sys
q = int(sys.argv[4]); P = 8
Y = [R[i] / V[i] - sum(beta[a] * G[i][a] for a in range(k)) for i in range(N)]
print('beta', [round(x, 3) for x in beta])
for c in range(q):
    row = []
    for s in range(P):
        l = [Y[i] for i in range(N) if J[i] % q == c and (J[i] - 1) * P // half == s]
        row.append('%6.2f' % (sum(l) / len(l)))
    print('j%%%d=%2d' % (q, c), ' '.join(row))
