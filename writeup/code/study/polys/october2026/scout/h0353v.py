from sympy import prime
for f in ['h0353.g12','h0353.g13']:
    g=[list(map(int,l.split())) for l in open('/tmp/prime/scout/'+f) if l.strip()]
    n=len(g); flat=sorted(x for r in g for x in r)
    assert all(len(r)==n for r in g) and flat==[prime(i) for i in range(1,n*n+1)]
    d=lambda a,b: not set(str(a))&set(str(b))
    assert all(d(g[i][j],g[i][j+1]) for i in range(n) for j in range(n-1)) and all(d(g[i][j],g[i+1][j]) for i in range(n-1) for j in range(n))
    print(f,'verified n =',n)
