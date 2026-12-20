#!/usr/bin/env python3
"""Brede zoektocht naar korte gesloten formules f(n) voor 225->4 ... 8281->10, met hold-out."""
import math, itertools, sys
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
primes=[p for p in range(3,80) if all(p%d for d in range(2,int(p**.5)+1))]
HOLD=[((p*q)**2,(p+q)//2) for p,q in itertools.combinations(primes,2) if (p*q)**2 not in dict(PAREN)]
HOLD=HOLD[:200]
def dsum(x,b=10):
    s=0
    while x: s+=x%b; x//=b
    return s
def rev(x): return int(str(x)[::-1])
def isqrt4(n): return math.isqrt(math.isqrt(n))
def cs(n): r=math.isqrt(n); return r+(r*r<n)
def cs4(n): m=math.isqrt(n); return cs(m)
# basiskenmerken (naam, functie)
BASE=[("n",lambda n:n),("m",lambda n:math.isqrt(n)),("r4",lambda n:isqrt4(n)),("c4",lambda n:cs4(n)),
      ("ds(n)",lambda n:dsum(n)),("ds(m)",lambda n:dsum(math.isqrt(n))),("ds2(n)",lambda n:dsum(n,2)),("ds2(m)",lambda n:dsum(math.isqrt(n),2)),
      ("ds3(n)",lambda n:dsum(n,3)),("ds3(m)",lambda n:dsum(math.isqrt(n),3)),("bits(n)",lambda n:n.bit_length()),("bits(m)",lambda n:math.isqrt(n).bit_length()),
      ("len(n)",lambda n:len(str(n))),("rev(n)",rev),("rev(m)",lambda n:rev(math.isqrt(n))),("dig1(n)",lambda n:int(str(n)[0])),("digl(n)",lambda n:n%10),
      ("digmax(n)",lambda n:max(map(int,str(n)))),("digmax(m)",lambda n:max(map(int,str(math.isqrt(n))))),
      ("dprod(n)",lambda n:math.prod(map(int,str(n)))),("dprod(m)",lambda n:math.prod(map(int,str(math.isqrt(n))))),
      ("ds(n^2)",lambda n:dsum(n*n)),("ds(r4)",lambda n:dsum(isqrt4(n))),("c(√(m+1))",lambda n:cs(math.isqrt(n)+1))]
CONST=list(range(0,25))
def feats(n):
    out={}
    for name,fn in BASE:
        try: out[name]=fn(n)
        except Exception: out[name]=None
    return out
F5=[feats(n) for n,_ in PAREN]; FH=[feats(n) for n,_ in HOLD]
Y5=[f for _,f in PAREN]; YH=[f for _,f in HOLD]
OPS={"+":lambda a,b:a+b,"-":lambda a,b:a-b,"*":lambda a,b:a*b,"//":lambda a,b:a//b if b else None,"%":lambda a,b:a%b if b else None,
     "max":max,"min":min}
UN={"":lambda a:a,"sqrt":lambda a:math.isqrt(a) if a>=0 else None,"csqrt":lambda a:cs(a) if a>=0 else None,"sq":lambda a:a*a}
def evalexpr(tree,F):
    k=tree[0]
    if k=="c": return tree[1]
    if k=="f": return F[tree[1]]
    if k=="u":
        v=evalexpr(tree[2],F); return None if v is None else UN[tree[1]](v)
    a=evalexpr(tree[2],F); b=evalexpr(tree[3],F)
    if a is None or b is None: return None
    try: return OPS[tree[1]](a,b)
    except Exception: return None
def show(t):
    k=t[0]
    if k=="c": return str(t[1])
    if k=="f": return t[1]
    if k=="u": return f"{t[1]}({show(t[2])})" if t[1] else show(t[2])
    return f"({show(t[2])} {t[1]} {show(t[3])})"
atoms=[("f",name) for name,_ in BASE]+[("c",c) for c in CONST]
def test(t):
    for F,y in zip(F5,Y5):
        if evalexpr(t,F)!=y: return None
    h=sum(evalexpr(t,F)==y for F,y in zip(FH,YH))
    return h
hits=[]
# grootte 1-2: u(atom), u(atom op atom), u(u(atom) op atom)
lvl1=[("u",u,a) for u in UN for a in atoms if not (a[0]=="c" and u!="")]
for t in lvl1:
    h=test(t)
    if h is not None: hits.append((h,show(t)))
lvl2=[]
for op in OPS:
    for a in lvl1:
        for b in atoms+lvl1:
            if a[0]=="u" and a[1]=="" and b[0]=="c" and op in("max","min"): continue
            lvl2.append(("b",op,a,b))
print("uitdrukkingen niveau 2:",len(lvl2),file=sys.stderr)
for t in lvl2:
    h=test(t)
    if h is not None: hits.append((h,show(t)))
    for u in ("sqrt","csqrt"):
        h=test(("u",u,t))
        if h is not None: hits.append((h,f"{u}({show(t)})"))
# niveau 3: (lvl2 op const) en (lvl2 op atom), alleen voor compacte lvl2
small2=[t for t in lvl2 if t[3][0]=="c" or t[3][0]=="f"]
print("niveau 3 basis:",len(small2),file=sys.stderr)
for t in small2:
    for op in OPS:
        for b in atoms:
            tt=("b",op,t,b); h=test(tt)
            if h is not None: hits.append((h,show(tt)))
hits.sort(reverse=True)
print(f"hold-out grootte: {len(HOLD)}; treffers op de 5 paren: {len(hits)}")
for h,s in hits[:40]: print(f"{h:>4}/{len(HOLD)}  {s}")
