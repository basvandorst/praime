import json,sys
from sym import mulm, powm, invm
ex=json.load(open('exact30.json'))
mods=[int(x) for x in sys.argv[1:]] if len(sys.argv)>1 else [int(m) for m in ex]
for m in mods:
    E=ex[str(m)]; G=E['G']; g=len(G)
    found=[]
    for k in (2,4,8,16,32,-1):
      for c in range(0,g if g<64 else 64):
        for d in range(0,4):
          ok=True; cnt=0
          for n in range(12,25):
            pi=dict(zip(G,E['pi'][str(n)]))
            for a in G:
                b=powm(a,k,m) if k>0 else invm(a,m)
                xx=mulm(powm(2,(c*n)%(g*8) ,m),powm(3,(d*n)%(g*8),m),m) if True else 1
                b=mulm(b,xx,m)
                if b not in pi: ok=False;break
                if pi[a]!=pi[b]: ok=False; break
            if not ok: break
          if ok: found.append((k,c,d))
    print(m,g,found[:12],len(found))
