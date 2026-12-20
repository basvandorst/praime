import json
from feat import split,deg,pmod,name,factor
T=json.load(open('x4_tables.json'))
def mulmod(a,b,m):
    r=0
    while b:
        if b&1: r^=a
        b>>=1;a<<=1
    return pmod(r,m)
def inv(x,m):
    for y in range(1,1<<deg(m)):
        if mulmod(x,y,m)==1: return y
    return None
def tr(x,m):
    d=deg(m);s=0;y=x
    for _ in range(d): s^=y; y=mulmod(y,y,m)
    return s
def irred(p): return len(factor(p))==1
if __name__=="__main__":
  res={}
  for cs,v in sorted(T.items(),key=lambda kv:int(kv[0],16)):
      b=v['b']
      if deg(b)<1 or not irred(b): continue
      c=int(cs,16);tab={int(r):s for r,s in v['table'].items()}
      fits=[]
      for lam in range(1<<deg(b)):
          for sig in (1,-1):
              ok=True
              for r,s in tab.items():
                  x=pmod(mulmod(mulmod(r,r,b),mulmod(r,r,b),b)^c,b)
                  if x==0: ok=False;break
                  val=sig*(-1)**tr(mulmod(lam,inv(x,b),b),b)
                  if val!=s: ok=False;break
              if ok: fits.append((lam,sig))
      a,_=split(c)
      print(cs,'b=',name(b),'a=',name(a) if a else '0','fits',[(name(l) if l else '0',s) for l,s in fits])
