from sympy import prime
P=[prime(i) for i in range(1,260)]
for N in range(100,204,2):
    c=[sum(1 for p in P[:N] if str(d) in str(p)) for d in range(10)]
    print(N, N//2, 'odd' if (N//2)%2 else 'even', max(c), c.index(max(c)), sorted(c,reverse=True)[:3])
