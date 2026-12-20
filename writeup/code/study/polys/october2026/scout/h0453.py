import itertools, math, sys, time
from sympy import primerange
P=list(primerange(3,int(sys.argv[1])))
E3=int(sys.argv[2]); E4=int(sys.argv[3])
t=time.time(); found=[]
def run(S,E):
    tab={}
    sig=[[ (p**(e+1)-1)//(p-1) for e in range(E+1)] for p in S]
    pw=[[p**e for e in range(E+1)] for p in S]
    for ev in itertools.product(range(1,E+1),repeat=len(S)):
        num=1;den=1
        for i,e in enumerate(ev): num*=sig[i][e]; den*=pw[i][e]
        if num>=2*den: continue
        g=math.gcd(num,den); key=(num//g,den//g)
        if key in tab:
            for ov in tab[key]:
                if all(a!=b for a,b in zip(ov,ev)): found.append((S,ov,ev,key))
            tab[key].append(ev)
        else: tab[key]=[ev]
for k in (2,3):
    for S in itertools.combinations(P,k): run(S,E3)
for S in itertools.combinations(P[:int(sys.argv[4])],4): run(S,E4)
for S in itertools.combinations(P[:int(sys.argv[5])],5): run(S,int(sys.argv[6]))
print("time",time.time()-t)
for f in found:
    S,a,b,key=f
    A=math.prod(p**e for p,e in zip(S,a)); B=math.prod(p**e for p,e in zip(S,b))
    print(S,a,b,key,min(A,B),max(A,B))
