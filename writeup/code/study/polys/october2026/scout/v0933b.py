import gmpy2, time
from sympy import isprime
from sympy.ntheory.modular import crt
def fam(L):
    M2=2**L; M5=5**L; H=5*10**(L-1)
    u=int(crt([M2,M5],[1,M5-1])[0])
    return {'F2 u(...249)':u,'F3 -u(...751)':10**L-u,'F4 u+H':(u+H)%10**L,'F5 -u+H':(10**L-u+H)%10**L,'F1 H-1':H-1}
t0=time.time(); res={}
for L in range(2,1200):
    for k,v in fam(L).items():
        if 10**(L-1)<=v<10**L and gmpy2.is_prime(v,30):
            res.setdefault(k,[]).append(L)
    if time.time()-t0>45: print("stopped at L",L); break
for k in res: print(k,res[k])
L=160; v=fam(L)['F5 -u+H']
print("L=160 F5: digits",len(str(v)),"p^3 ends with p:",pow(v,3,10**L)==v,"gmpy prime:",gmpy2.is_prime(v,50),"sympy isprime:",isprime(v))
print(v)
