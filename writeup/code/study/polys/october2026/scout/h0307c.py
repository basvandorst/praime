import gmpy2
Q=gmpy2.mpz(2)**136279841-1
N=7*Q
k=20000000
hi,lo=gmpy2.t_divmod(N,gmpy2.mpz(10)**k)
a=gmpy2.digits(hi); b=gmpy2.digits(lo).zfill(k)
s=sum(a.count(str(d))*d for d in range(10))+sum(b.count(str(d))*d for d in range(10))
print(len(a)+len(b), s, s==7+184595719+7*2192)
hi,lo=gmpy2.t_divmod(Q,gmpy2.mpz(10)**k)
a=gmpy2.digits(hi); b=gmpy2.digits(lo).zfill(k)
print(sum(a.count(str(d))*d for d in range(10))+sum(b.count(str(d))*d for d in range(10)))
