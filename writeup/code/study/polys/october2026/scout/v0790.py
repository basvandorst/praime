import sys, gmpy2, time
def langford(n):
    seq=[0]*(2*n); out=[]
    def rec(k):
        if k==0:
            out.append(seq[:]); return
        for i in range(2*n-k-1):
            if seq[i]==0 and seq[i+k+1]==0:
                seq[i]=seq[i+k+1]=k; rec(k-1); seq[i]=seq[i+k+1]=0
    rec(n); return out
for n in [3,4,7,8]:
    L=langford(n)
    vals=sorted(int(''.join(map(str,s))) for s in L)
    pr=[v for v in vals if gmpy2.is_prime(v)]
    print(n,len(L),'primes:',pr[:5], 'min', vals[0])
