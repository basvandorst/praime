import gmpy2, time
t0=time.time()
def chk(name,p,q,extra_ok):
    if extra_ok and gmpy2.is_prime(p,20) and gmpy2.is_prime(q,20):
        print("  HIT",name,"p digits",len(str(p)),"m digits",len(str(p*q)),flush=True); return True
    return False
print("(1,2) 3^k: p=(3^k-1)/2, q=3^k-2, k odd; known (3^k-1)/2 prime k:")
for k in [3,7,13,71,103,541,1091,1367,1627,4177]:
    T=gmpy2.mpz(3)**k; r=(T-3)//2
    chk("k=%d"%k,r+1,2*r+1, r%6==0)
print("(1,4) 5^k: p=(5^k-1)/4, q=5^k-4; known (5^k-1)/4 prime k:")
for k in [3,7,11,13,47,127,149,181,619,929,3407]:
    T=gmpy2.mpz(5)**k; r=(T-5)//4
    chk("k=%d"%k,r+1,4*r+1, r%10==0)
print("(2,5) 7^k: p=(7^k-2)/5, q=(7^k-5)/2, k=1 mod 4, scan k<=2500:")
for k in range(5,2501,4):
    T=gmpy2.mpz(7)**k; r=(T-7)//10
    if r%70: continue
    chk("k=%d"%k,2*r+1,5*r+1,True)
    if time.time()-t0>50: print("cap at k",k); break
print("elapsed %.1f"%(time.time()-t0))
