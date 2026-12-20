from math import comb, gcd
from sympy import primerange
bad=0; cnt=0
for p in primerange(3,400):
    for x in range(1,p):
        y=p-x
        A=sum(comb(p,j)*x**((p-1-j)//2)*(-y)**(j//2) for j in range(0,p+1,2))
        B=sum(comb(p,j)*x**((p-j)//2)*(-y)**((j-1)//2) for j in range(1,p+1,2))
        a,b=abs(A),abs(B); cnt+=1
        if not (x*a*a+y*b*b==p**p and gcd(a,b)==1 and a!=b and a>0 and b>0): bad+=1
print("cases",cnt,"bad",bad)
p=3;print([(x, ) for x in (1,2)])
for p in (3,5,7):
    x,y=1,p-1
    A=sum(comb(p,j)*x**((p-1-j)//2)*(-y)**(j//2) for j in range(0,p+1,2))
    B=sum(comb(p,j)*x**((p-j)//2)*(-y)**((j-1)//2) for j in range(1,p+1,2))
    print(p,x,y,abs(A),abs(B),x*A*A+y*B*B==p**p)
