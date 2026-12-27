import math, random
from fractions import Fraction as F
# Theorem BR on real degree-2 pieces, exact rationals
def piece(Y,x0):
    l=round((x0**4/Y)**(1/3)); D=x0**3
    return l,D
def BR(Y,x0,M):
    l,D=piece(Y,x0); W=(D-1)//M
    Sm=[];Sp=[]
    for t in range(l):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if r<=W: Sm.append(r)
        elif r>=D-W: Sp.append(r)
    S=len(Sm)+len(Sp); d=len(Sp)-len(Sm)
    R=sum(F(r,D)-F(1,2) for r in Sm)+sum(F(r,D)-F(1,2) for r in Sp)
    E=R-F(d,2)
    return S,d,R,E,l
print("== Theorem BR:  R(S) = Delta/2 + E,  |E| <= |S|/M ==")
rnd=random.Random(31337); bad=0; n=0; worst=0.0
for Y in [10**8, 10**10, rnd.randrange(10**9,10**10)]:
    A=math.isqrt(Y)
    for x0 in [A, A//2, A//3, int(A*0.8)]:
        l,D=piece(Y,x0)
        if l<4: continue
        M=max(2,4*int(math.isqrt(l)))
        S,d,R,E,l=BR(Y,x0,M); n+=1
        ok = abs(E) <= F(S,M) if S else E==0
        if not ok: bad+=1
        worst=max(worst,abs(float(E)))
        print("  Y=%-12d x0=%-7d l=%-5d M=%-4d |S|=%-4d Delta=%-4d |E|=%.6f  bound %.4f  %s"
              % (Y,x0,l,M,S,d,abs(float(E)),float(F(S,M)) if S else 0.0, "ok" if ok else "FAIL"))
print("  identity failures:", bad, "of", n, " max |E| =", round(worst,6), " (|E|<1/2 everywhere:", worst<0.5, ")")

print("== N_sub/l = 2*M*x0/l^2 = 8 sqrt(Y)/x0 at M = 4 sqrt(l), via gamma*l^3 = x0 ==")
for Y in (10**8,10**10):
    A=math.isqrt(Y)
    for x0 in (A, A//2, A//4):
        l=round((x0**4/Y)**(1/3)); M=4*math.sqrt(l)
        lhs=2*M*x0/l**2; rhs=8*math.sqrt(Y)/x0
        print("   Y=%-12d x0=%-8d l=%-6d  2Mx0/l^2=%.4f   8sqrtY/x0=%.4f   ratio %.4f" % (Y,x0,l,lhs,rhs,lhs/rhs))
print("   floor 8 at x0 = sqrt(Y): 8*sqrt(Y)/sqrt(Y) = 8")

print("== (x0+t) r_t = Y t^3 mod x0^3 (own check) ==")
f=0;n=0
for _ in range(60):
    Y=rnd.randrange(10**9,10**11); x0=rnd.randrange(500,5000); D=x0**3
    for t in range(0,60):
        r=(Y*(x0*x0-x0*t+t*t))%D; n+=1
        if ((x0+t)*r-Y*t**3)%D: f+=1
print("   failures", f, "of", n)
