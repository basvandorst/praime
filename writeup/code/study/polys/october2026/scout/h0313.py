import gmpy2,time,sys
n=int(sys.argv[1])
N=9*gmpy2.mpz(10)**n+1
t=time.time()
for a in (3,7,11,13):
    b=gmpy2.powmod(a,(N-1)//30,N)
    print(a, "fermat", gmpy2.powmod(b,30,N)==1, [gmpy2.gcd(gmpy2.powmod(b,e,N)-1,N)==1 for e in (15,10,6)], time.time()-t, flush=True)
    break
s=set(gmpy2.digits(N*N)); print(sorted(s))
