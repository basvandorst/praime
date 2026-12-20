import numpy as np
X=200000
sieve=np.ones(X+3,dtype=bool);sieve[:2]=False
for i in range(2,int((X+3)**.5)+1):
    if sieve[i]: sieve[i*i::i]=False
primes=np.nonzero(sieve)[0]
def reps(N):
    p=primes[primes<=N//2]
    p=p[sieve[N-p]]
    return set(p.tolist())|set((N-p).tolist())
qual=[]
for N in range(4,X-2,2):
    if not (reps(N)&reps(N+2)): qual.append(N)
print('first terms',qual[:20])
bad=[N for N in qual if N%6!=2]
print('qualifying N not 2 mod 6:',bad)
rule=[N for N in range(8,X-2,6) if not sieve[N-3]]
print('rule set == qualifying set (N>=8):',rule==[N for N in qual if N>=8], 'count',len(qual))
# count formula: floor((X-2)/6) ... compare
for Xc in (10**4,5*10**4,10**5,2*10**5-4):
    c=sum(1 for N in qual if N<=Xc)
    pi5=sum(1 for q in primes if q<=Xc-3 and q%6==5)
    print(Xc,'count',c,'formula (Xc-2)//6 - pi_{5 mod 6}(Xc-3) =',(Xc-2)//6-pi5)
