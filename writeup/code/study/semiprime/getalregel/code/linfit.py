# y = alpha*g1(n) + beta*g2(n) + gamma  with exact rational alpha,beta,gamma, g1,g2 small expressions.
# Also floor variant with small integer coefficients / denominator.
import sys
from math import isqrt
from fractions import Fraction as Fr
from itertools import combinations
X=[15,21,39,55,57]; Y=[4,5,8,8,11]
HOLD=[(33,7),(35,6),(51,10),(65,9),(77,9),(85,11),(91,10),(95,12),(115,14),(119,12)]
PROBE=X+[h for h,_ in HOLD]
def dsum(n): return sum(map(int,str(abs(n))))
def dprod(n):
    p=1
    for c in str(abs(n)): p*=int(c)
    return p
def rev(n): return int(str(abs(n))[::-1])
def csq(n): r=isqrt(n); return r+(r*r<n)
UN=[('isqrt',isqrt),('csqrt',csq),('dsum',dsum),('dprod',dprod),('rev',rev),('popc',lambda v:bin(v).count('1')),
    ('sq',lambda v:v*v),('tri',lambda v:v*(v+1)//2)]
BIN=[('+',lambda a,b:a+b),('-',lambda a,b:a-b),('*',lambda a,b:a*b),('//',lambda a,b:a//b),('%',lambda a,b:a%b)]
feats={}
def add(vec,e):
    if len(set(vec))<=1: return   # constants useless as features
    if vec not in feats: feats[vec]=e
base={tuple(PROBE):'n'}
consts=list(range(2,21))+[24,25,30,32,36,40,48,50,60,64,100]
add(tuple(PROBE),'n')
lvl1=dict(base)
lvl2={}
for name,f in UN:
    try: v=tuple(f(x) for x in PROBE); add(v,f'{name}(n)'); lvl2[v]=f'{name}(n)'
    except Exception: pass
for c in consts:
    for name,f in BIN:
        try:
            v=tuple(f(x,c) for x in PROBE); add(v,f'(n {name} {c})'); lvl2[v]=f'(n {name} {c})'
            v=tuple(f(c,x) for x in PROBE); add(v,f'({c} {name} n)'); lvl2[v]=f'({c} {name} n)'
        except Exception: pass
# level 3: unary(level2), level2 op const
for v2,e2 in list(lvl2.items()):
    for name,f in UN:
        try: v=tuple(f(x) for x in v2); add(v,f'{name}({e2})')
        except Exception: pass
    for c in consts:
        for name,f in BIN:
            try: v=tuple(f(x,c) for x in v2); add(v,f'({e2} {name} {c})')
            except Exception: pass
print(len(feats),"features",file=sys.stderr)
F=list(feats.items())
sols=[]
# single feature: y = a*g + b
for v,e in F:
    g=[Fr(t) for t in v[:5]]
    if g[0]==g[1]: continue
    a=Fr(Y[1]-Y[0])/(g[1]-g[0]); b=Y[0]-a*g[0]
    if all(a*g[i]+b==Y[i] for i in range(5)):
        hold=sum(a*v[5+i]+b==HOLD[i][1] for i in range(10))
        sols.append((1,hold,f'{a}*{e} + {b}'))
# two features
import numpy as np
Yv=np.array(Y,dtype=float)
cnt=0
for (v1,e1),(v2,e2) in combinations(F,2):
    A=np.array([[v1[i],v2[i],1.0] for i in range(5)])
    sol,res,rk,sv=np.linalg.lstsq(A,Yv,rcond=None)
    if rk<3: continue
    if np.max(np.abs(A@sol-Yv))>1e-6: continue
    # exact rational check
    M=[[Fr(v1[i]),Fr(v2[i]),Fr(1)] for i in range(5)]
    a=Fr(sol[0]).limit_denominator(10000); b=Fr(sol[1]).limit_denominator(10000); c=Fr(sol[2]).limit_denominator(10000)
    if not all(a*M[i][0]+b*M[i][1]+c==Y[i] for i in range(5)): continue
    hold=sum(a*v1[5+i]+b*v2[5+i]+c==HOLD[i][1] for i in range(10))
    size=len(e1)+len(e2)
    sols.append((size,hold,f'{a}*{e1} + {b}*{e2} + {c}'))
    cnt+=1
sols.sort(key=lambda s:(-s[1],s[0]))
print(len(sols),"solutions")
for s in sols[:300]: print(s)
