import gmpy2,time
t=time.time()
p=gmpy2.mpz(10)**1888529-gmpy2.mpz(10)**944264-1
for k in (4,7):
    q=(p**k).digits()
    print(k,len(q),sorted(set('0123456789')-set(q)))
print(time.time()-t)
