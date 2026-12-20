import random
from fractions import Fraction as Fr
def trim(p):
    while p and p[-1]==0: p.pop()
    return p
def prem(a,b):
    a=a[:];db=len(b)-1
    while len(a)-1>=db and a:
        c=a[-1]/b[-1];s=len(a)-1-db
        for i in range(len(b)): a[s+i]-=c*b[i]
        a.pop(); trim(a)
    return a
def res(a,b):
    a=[Fr(x) for x in a];b=[Fr(x) for x in b];r=Fr(1)
    while True:
        da,db=len(a)-1,len(b)-1
        if db==0: return r*b[0]**da
        rr=prem(a,b)
        if not rr: return Fr(0)
        dr=len(rr)-1
        r*=(-1)**(da*db)*b[-1]**(da-dr)
        a,b=b,rr
def disc(exps,n):
    F=[0]*(n+1)
    for e in exps: F[e]=1
    dF=[i*F[i] for i in range(1,n+1)]
    D=(-1)**(n*(n-1)//2)*res(F,dF)
    assert D.denominator==1
    return int(D)
def sqfree2(exps,n):
    f=sum(1<<e for e in exps)
    d=sum(1<<(e-1) for e in exps if e&1)
    def pmod(a,b):
        db=b.bit_length()
        while a.bit_length()>=db: a^=b<<(a.bit_length()-db)
        return a
    a,b=f,d
    while b: a,b=b,pmod(a,b)
    return a==1
random.seed(7);fails=0;cnt={'P1a':0,'P1b':0,'P2':0}
tries=0
while sum(cnt.values())<150 and tries<20000:
    tries+=1
    kind=random.choice(['P1a','P1b','P2'])
    if kind=='P1a':
        n=random.choice([x for x in range(25,61) if x%2]); s=n%4
        pool=[e for e in range(1,n) if e%4 in (0,s)]
        exps=[0,n]+random.sample(pool,random.choice([1,3,5]))
        pred=1 if n%8 in (1,7) else 5
    elif kind=='P1b':
        n=random.choice(range(24,61,4)); s=random.choice([1,3])
        odd=[e for e in range(1,n) if e%4==s]; ev=[e for e in range(4,n,4)]
        k=random.choice([1,3,5]); no=random.randint(1,k)
        exps=[0,n]+random.sample(odd,no)+random.sample(ev,k-no)
        pred=5 if n%8==4 else 1
    else:
        n=random.choice(range(26,63,4)); j=random.choice([e for e in range(1,n) if e%2 and (e+n//2)%4==0])
        evs=[e for e in range(2,n,2) if (e<j and e%8==0) or (e>j and (n-e)%8==0)]
        k=random.choice([0,2,4])
        if len(evs)<k: continue
        exps=[0,n,j]+random.sample(evs,k); pred=5
    if len(set(exps))!=len(exps) or not sqfree2(exps,n): continue
    D=disc(exps,n); cnt[kind]+=1
    if D%8!=pred: fails+=1; print("FAIL",kind,n,sorted(exps),D%8,pred)
print(cnt,"fails",fails)
