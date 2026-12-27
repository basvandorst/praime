import math, random
from fractions import Fraction as F
from sympy import divisors
seed=286286; rnd=random.Random(seed)

# A. BR2 on real degree-2 pieces, exact rationals: jumps in {0,(-1)^(d+1)} and sum = (-1)^(d+1)|F|
def piece_len(Y,x0): return max(2,int(round((x0**4/Y)**(1.0/3))))
bad=0; pts=0; jumpset=set(); pieces=0
for Y0 in (10**8,10**10):
    for _ in range(4):
        Y=rnd.randrange(Y0,2*Y0); x0=math.isqrt(Y); L=piece_len(Y,x0)
        acc=0; nF=0
        for t in range(L):
            Q=F(Y,x0+t); P=F(Y,x0)-F(Y*t,x0**2)+F(Y*t*t,x0**3)
            j=math.floor(Q)-math.floor(P); jumpset.add(j); acc+=j; nF+= (j!=0); pts+=1
        pieces+=1
        if acc!=-nF: bad+=1
print("A. BR2 d=2: pieces %d, points %d, jump set %s, sum=-|F| failures %d" % (pieces,pts,sorted(jumpset),bad))

# B. Proposition R1, exact integers
def nd(Y,M,A): return sum(1 for x in range(1,A+1) if M*min(Y%x,x-(Y%x))<x)
def r1(Y,M,A):
    tot=0
    for nn in range(-(A//M),A//M+1):
        if Y+nn<1: continue
        tot+=sum(1 for x in divisors(Y+nn) if x<=A and M*abs(nn)<x)
    return tot
rb=0
for (Y0,M) in ((10**8,100),(10**8,316),(10**7,500)):
    for _ in range(2):
        Y=rnd.randrange(Y0,2*Y0); A=math.isqrt(Y)
        a,b=nd(Y,M,A),r1(Y,M,A)
        if a!=b: rb+=1
        print("   R1: Y=%d M=%d ND=%d RHS=%d %s"%(Y,M,a,b,"OK" if a==b else "MISMATCH"))
print("B. Proposition R1 failures:",rb,"of 6")

# C. taper ratio pointwise vs mean: is 1+ln(M/2) an average?
def shell(Y,H,A): return sum(1 for x in range(1,A+1) if min(Y%x,x-(Y%x))<H)
for (Y0,M) in ((10**8,100),(10**8,1000)):
    rel=[]
    for _ in range(8):
        Y=rnd.randrange(Y0,2*Y0); A=math.isqrt(Y); H=max(1,A//M)
        rel.append((shell(Y,H,A)/nd(Y,M,A))/(1+math.log(M/2)))
    rel.sort()
    print("C. Y~%g M=%d rel to 1+ln(M/2): median %.4f  min %.4f  max %.4f  (2A/M = %d)"
          % (Y0,M,rel[len(rel)//2],rel[0],rel[-1], 2*math.isqrt(Y0)//M))
