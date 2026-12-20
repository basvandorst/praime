import sys,collections
fn=sys.argv[1]; q=int(sys.argv[2]); n=int(sys.argv[3]); I=int(sys.argv[4]); N=q**n; base=I*I/N
def ev(dig,c):
    v=0
    for d in reversed(dig): v=(v*c+d)%q
    return v
grp=collections.defaultdict(lambda:[0,0.0,0.0,0.0])
for l in open(fn):
    r=l.split(); g=int(r[0]); S=float(r[2]); A=float(r[3])
    dig=[]; x=g
    while x: dig.append(x%q); x//=q
    w=sum(1 for c in range(q) if ev(dig,c)==0)
    G=grp[w]; G[0]+=1; G[1]+=A-base*S; G[2]+=base*S; G[3]+=A
tE=sum(G[1] for G in grp.values())
print(fn,"total sumE/base (monic-leading shifts only) %.4f"%(tE/base*(1)))
for w in sorted(grp):
    c,E,H,A=grp[w]; print("  linear factors %d: shifts %7d  N*eps = %+.4f  (poisson sd %.3f)"%(w,c,N*E/H,N*A**0.5/H))
