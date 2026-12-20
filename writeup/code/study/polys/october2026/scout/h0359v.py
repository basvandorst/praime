from sympy import prime
c=list(map(int,open('/tmp/prime/scout/h0359.txt').read().split()))
N=len(c); assert sorted(c)==[prime(i) for i in range(1,N+1)]
dis=lambda a,b: not set(str(a))&set(str(b))
assert all(dis(c[i],c[(i+1)%N]) for i in range(N)) and all(dis(c[i],c[i+N//2]) for i in range(N//2))
print('verified N =',N)
