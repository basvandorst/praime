import cmath, math
M=0b10011  # t^4+t+1
def mulmod(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
        if a&16:a^=M
    return r
def pm(a,m):
    dm=m.bit_length()-1
    while a and a.bit_length()-1>=dm: a^=m<<(a.bit_length()-1-dm)
    return a
g=2  # t is primitive mod t^4+t+1
LOG={};x=1
for i in range(15): LOG[x]=i; x=mulmod(x,g)
A=pm(0b110,M);B=pm(0b111,M)
print("log(t^2+t)=",LOG[A],"log(t^2+t+1)=",LOG[B])
for j in [1,2,4,7,5]:
    c=[0j]*4
    for k in range(4):
        for F in range(1<<k,2<<k):
            r=pm(F,M)
            if r==0: continue
            c[k]+=cmath.exp(2j*math.pi*j*LOG[r]/15)
    # divide by (1-u)
    q=[c[0]]; 
    for k in range(1,4): q.append(c[k]+q[-1])
    a,b=q[1],q[2]
    disc=cmath.sqrt(a*a-4*b); w1=(-a+disc)/2; w2=(-a-disc)/2  # inverse roots: 1+a u+b u^2=(1-w1u)(1-w2u) => w1+w2=-a, w1w2=b
    print("j=%d L=%s rem=%.2e |w|=%.6f %.6f  arg/2pi=%.6f %.6f"%(j,[complex(round(x.real,6),round(x.imag,6)) for x in c],abs(q[3]),abs(w1),abs(w2),cmath.phase(w1)/(2*math.pi),cmath.phase(w2)/(2*math.pi)))
