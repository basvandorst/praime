import sys,json,math
import gmpy2
from gmpy2 import mpz,powmod,gcd
from sympy import primerange
from sympy.ntheory.modular import crt
m=int(sys.argv[1]); t=int(sys.argv[2])
ch={int(k):v for k,v in json.load(open('h0398_cover.json')).items()}
P=math.prod(ch)
A0=int(crt(list(ch),[((b-1)*pow(10,-(m+1),p))%p for p,b in ch.items()])[0])
A=mpz(A0+t*P); N=A*mpz(10)**m+1
print('A=',A); print('digits',len(str(N)), 'A<10^m', A<mpz(10)**m)
F=mpz(10)**m
ok=None
for a in range(2,50):
    if powmod(a,N-1,N)!=1: print('not prime'); sys.exit()
    if gcd(powmod(a,(N-1)//2,N)-1,N)==1 and gcd(powmod(a,(N-1)//5,N)-1,N)==1: ok=a; break
print('Pocklington witness a=',ok,'F^2>N',F*F>N)
SP=mpz(1)
for q in primerange(2,100000): SP*=q
s=str(N); bad=0; cnt=0
for i in range(1,len(s)):
    for c in '0123456789':
        x=mpz(s[:i]+c+s[i:]); cnt+=1
        g=gcd(x,SP)
        if 1<g<x: continue
        if powmod(2,x-1,x)!=1: continue
        bad+=1; print('PRP insertion',i,c)
print('insertions checked',cnt,'non-composite',bad)
