import gmpy2
from gmpy2 import mpz, is_prime, isqrt, gcd
# debug: D=2.. print first candidates and parity
for D in (2,3,5,6,7,10,11):
    r=isqrt(D); m,d,a=0,1,int(r); a0=int(r); p0,p1=1,int(a); q0,q1=0,1; steps=0; unit=None; found={}
    while steps<200:
        N=p1*p1-D*q1*q1
        if abs(N)==1 and unit is None: unit=(p1,q1)
        if abs(N)>1 and D%abs(N)==0 and p1%abs(N)==0: found.setdefault(abs(N),(p1//abs(N),q1))
        if unit is not None and steps>0 and a==2*a0: break
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; p0,p1=p1,a*p1+p0; q0,q1=q1,a*q1+q0; steps+=1
    print(D,"unit",unit,"found",found)
    if unit:
        u,v=unit
        for Q,(x,y) in list(found.items())+[(1,unit)]:
            Qp=D//Q
            for k in range(6):
                print("   Q",Q,"x",x,"y",y,"Qx^2-Q'y^2 =",Q*x*x-Qp*y*y, "primes?",is_prime(x),is_prime(y))
                x,y=x*u+Qp*y*v,y*u+Q*x*v
