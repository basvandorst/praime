import sys, math
def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def irr(d):
    out=[]
    for low in range(1<<d):
        P=(1<<d)|low
        ok=True
        for e in range(1,d//2+1):
            for q in irrs[e]:
                if pmod(P,q)==0: ok=False;break
            if not ok: break
        if ok: out.append(P)
    return out
n=int(sys.argv[1]); D=14
irrs={}
for d in range(1,D+1): irrs[d]=irr(d)
def Icount(d):
    s=0
    for e in range(1,d+1):
        if d%e==0:
            m=d//e; mu=1; x=m; p=2
            while p<=x:
                if x%p==0:
                    x//=p
                    if x%p==0: mu=0;break
                    mu=-mu
                p+=1
            s+=mu*2**e
    return s//d
tail=0.0
for d in range(D+1,200): q=2.0**d; tail+=Icount(d)*(math.log1p(-4/q)-4*math.log1p(-1/q))
for line in open('s4c.txt'):
    h,hp,j,c=line.split(); h=int(h);hp=int(hp);j=int(j);c=float(c)
    pts=[0,h,j,j^hp]
    v=1.0
    for d in range(1,D+1):
        q=2.0**d
        for P in irrs[d]:
            nu=len(set(pmod(x,P) for x in pts))
            v*=(1-nu/q)/(1-1/q)**4
    v*=math.exp(tail)
    print(h,hp,j,c,v, (c/v-1) if v else (c==0))
