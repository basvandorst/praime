import sys,collections
fn=sys.argv[1]; q=int(sys.argv[2]); n=int(sys.argv[3]); N=q**n; jmin=int(sys.argv[4]) if len(sys.argv)>4 else 0
tothl=0; grp=collections.defaultdict(lambda:[0,0.0,0.0,0.0])
def ev(dig,c):  # value of poly at t=c mod q
    v=0
    for d in reversed(dig): v=(v*c+d)%q
    return v
for l in open(fn):
    r=l.split(); g=int(r[0]); j=int(r[1]); rho=float(r[4]); hl=float(r[5]); tothl+=hl
    if j<jmin: continue
    dig=[]; x=g
    while x: dig.append(x%q); x//=q
    pat=tuple(ev(dig,c) for c in range(q))
    # canonical under global sign (g -> -g)
    neg=tuple((-p)%q for p in pat); key=min(pat,neg)
    G=grp[key]; G[0]+=1; G[1]+=rho; G[2]+=hl; G[3]+=rho*rho
tot=0
for k in sorted(grp, key=lambda k:(sum(1 for x in k if x==0),k)):
    c,rho,hl,sq=grp[k]; tot+=rho
    print(k,c,"Hfrac %.4f contrib %+.4f +- %.4f local %+.3f +- %.3f"%(hl/tothl,N*rho/tothl,N*sq**0.5/tothl,N*rho/hl,N*sq**0.5/hl))
print("total",N*tot/tothl)
