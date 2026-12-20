import sys, gmpy2
from gmpy2 import mpz, is_prime, isqrt, iroot
def count_bases(p):
    p=int(p); cnt=0; reps=[]
    a=1
    while a*(a+1)*(a+1)<=p:
        b=isqrt((p-a)//a)
        if b>a and (p-a)%b==0:
            c=(p-a)//b-a*b
            if 0<=c<b: cnt+=1; reps.append((int(b),(a,int(c),a)))
        a+=1
    B=int(iroot(mpz(p),4)[0])+2
    for b in range(2,B+1):
        d=[]; x=p
        while x: d.append(x%b); x//=b
        if len(d)>=3 and d==d[::-1]: cnt+=1; reps.append((b,tuple(d[::-1])))
    return cnt, reps
res=[]
for line in open(sys.argv[1]):
    v=int(line)
    if not is_prime(v): continue
    c,reps=count_bases(v)
    res.append((c,v))
res.sort(reverse=True)
print("palprimes:",len(res))
for c,v in res[:8]: print(c,v)
if len(sys.argv)>2:
    c,reps=count_bases(int(sys.argv[2])); print(sys.argv[2],c,sorted(b for b,_ in reps))
