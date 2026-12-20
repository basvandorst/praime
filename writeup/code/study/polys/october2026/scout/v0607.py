import gmpy2,time
t=time.time()
for name,A,B,s in [('10^474500+999*10^237249+1',474500,237249,1),('10^1888529-10^944264-1',1888529,944264,-1)]:
    p=gmpy2.mpz(10)**A+s*(999 if s==1 else 1)*gmpy2.mpz(10)**B+s
    d=p.digits()
    print(name,'palindrome',d==d[::-1],'digits',len(d))
    for k in (2,3):
        q=(p**k).digits()
        print(' power',k,'digits',len(q),'digit set',sorted(set(q)),'missing',sorted(set('0123456789')-set(q)))
print(time.time()-t)
