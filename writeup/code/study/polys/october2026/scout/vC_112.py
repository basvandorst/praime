from sympy import isprime
res_ok=0; res_bad=0; pseudo=[]
for n in range(4,400):
    N=2**(n-1)+3
    s=4
    for _ in range(n-2): s=(s*s-2)%N
    val=(s*pow(2,-1,N)+(2**n-1))%N
    want=0 if n%2 else (N-9)%N
    if isprime(N):
        if val==want: res_ok+=1
        else: res_bad+=1; print("prime N fails",n)
    else:
        if val==want: pseudo.append(n)
print("primes ok:",res_ok,"bad:",res_bad,"composite N passing (pseudoprimes) n=",pseudo)
