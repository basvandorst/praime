import gmpy2, sys, time, math
from gmpy2 import mpz
from collections import deque
e=int(sys.argv[1]); K=int(sys.argv[2]); budget=float(sys.argv[3])
M=mpz(2)**e-1; t0=time.time(); hits=[]
for k in range(3,K+1,2):
    if time.time()-t0>budget: print("stopped at k",k); break
    x0=M//k; lg=math.log(int(x0))
    s=gmpy2.next_prime(max(mpz(2),x0-int(k*lg/2)))
    w=deque([s])
    while len(w)<k: w.append(gmpy2.next_prime(w[-1]))
    S=sum(w)
    while S<M:
        n=gmpy2.next_prime(w[-1]); S+=n-w.popleft(); w.append(n)
    while S>M:
        p=gmpy2.prev_prime(w[0]); S+=p-w.pop(); w.appendleft(p)
    if S==M: hits.append((k,w[0],w[-1])); print("HIT k",k,"first",w[0],"last",w[-1],flush=True)
print("e",e,"hits",len(hits),"t=%.1f"%(time.time()-t0))
