import gmpy2, sys, time
from gmpy2 import mpz
k=int(sys.argv[1]); lim=int(sys.argv[2]); t0=time.time()
R=mpz(1)
for j in range(1,k+1): R*=j
n=1; S=k*(k+1)//2
while n<=lim and time.time()-t0<100:
    P=R+1
    if gmpy2.is_prime(P,1) and gmpy2.is_prime(P+S,1) and gmpy2.is_prime(P,20) and gmpy2.is_prime(P+S,20):
        print("k",k,"n",n,"digits",len(str(P)),"t=%.1f"%(time.time()-t0)); break
    R=R*(n+k)//n; n+=1; S+=k
else:
    print("k",k,"none up to",n-1,"t=%.1f"%(time.time()-t0))
