# Bottom-up expression enumeration, dedup by value vector on probe inputs.
import sys
from math import isqrt
X=[15,21,39,55,57]; Y=(4,5,8,8,11)
PROBE=X+[9,25,33,35,51,65,77,85,91,105,100,2,7]   # extra inputs to separate expressions
def dsum(n): return sum(map(int,str(abs(n))))
def dprod(n):
    p=1
    for c in str(abs(n)): p*=int(c)
    return p
def rev(n): return int(str(abs(n))[::-1])*(1 if n>=0 else -1)
def popc(n): return bin(abs(n)).count('1')
def ndig(n): return len(str(abs(n)))
def csqrt(n): r=isqrt(n); return r+(r*r<n)
def rsqrt(n): # rounded sqrt
    r=isqrt(n); return r+1 if (r+1)**2-n < n-r*r else r
def tri(n): return n*(n+1)//2
UN=[('isqrt',lambda v:isqrt(v) if v>=0 else None),
    ('csqrt',lambda v:csqrt(v) if v>=0 else None),
    ('rsqrt',lambda v:rsqrt(v) if v>=0 else None),
    ('dsum',dsum),('dprod',dprod),('rev',rev),('popc',popc),('ndig',ndig),
    ('sq',lambda v:v*v if abs(v)<10**6 else None),
    ('neg',lambda v:-v),('abs',abs),
    ('half',lambda v:v//2),('d3',lambda v:v//3),('d4',lambda v:v//4),('d5',lambda v:v//5),
    ('m2',lambda v:v%2),('m3',lambda v:v%3),('m4',lambda v:v%4),('m5',lambda v:v%5),('m6',lambda v:v%6),
    ('m7',lambda v:v%7),('m8',lambda v:v%8),('m9',lambda v:v%9),('m10',lambda v:v%10),('m11',lambda v:v%11),('m12',lambda v:v%12),('m13',lambda v:v%13),('m16',lambda v:v%16),
    ('tens',lambda v:abs(v)//10),('ones',lambda v:abs(v)%10),
    ('fdiv_by',None)]
BIN=[('+',lambda a,b:a+b),('-',lambda a,b:a-b),('*',lambda a,b:a*b if abs(a*b)<10**9 else None),
     ('//',lambda a,b:a//b if b>0 else None),('%',lambda a,b:a%b if b>0 else None),
     ('max',max),('min',min),('^',lambda a,b:a**b if 0<=b<=4 and abs(a)<10**4 else None)]
MAXSIZE=int(sys.argv[1]) if len(sys.argv)>1 else 5
# level[size] = dict vec->expr
seen={}
levels={1:{}}
def add(size,vec,expr):
    if vec in seen: return
    seen[vec]=expr
    levels.setdefault(size,{})[vec]=expr
add(1,tuple(PROBE),'n')
for c in range(0,21):
    add(1,tuple([c]*len(PROBE)),str(c))
for c in [24,25,30,32,36,40,48,50,60,64,100]:
    add(1,tuple([c]*len(PROBE)),str(c))
sol=[]
def check(vec,expr,size):
    if vec[:5]==Y: sol.append((size,expr))
for size in range(2,MAXSIZE+1):
    new={}
    # unary
    for name,f in UN:
        if f is None: continue
        for vec,expr in list(levels.get(size-1,{}).items()):
            try: nv=tuple(f(v) for v in vec)
            except Exception: continue
            if any(v is None for v in nv): continue
            if nv in seen: continue
            new[nv]=f'{name}({expr})'
    # binary: sizes s1+s2+1=size
    for s1 in range(1,size-1):
        s2=size-1-s1
        for v1,e1 in levels.get(s1,{}).items():
            for v2,e2 in levels.get(s2,{}).items():
                for name,f in BIN:
                    try: nv=tuple(f(a,b) for a,b in zip(v1,v2))
                    except Exception: continue
                    if any(v is None for v in nv): continue
                    if nv in seen or nv in new: continue
                    new[nv]=f'({e1} {name} {e2})'
    for vec,expr in new.items():
        add(size,vec,expr); check(vec,expr,size)
    print(f'size {size}: {len(new)} new vectors, {len(sol)} solutions so far',file=sys.stderr,flush=True)
for s,e in sorted(sol): print(s,e)
