import sys,collections
fn=sys.argv[1]; q=int(sys.argv[2])
def ev(dig,c):
    v=0
    for d in reversed(dig): v=(v*c+d)%q
    return v
grp=collections.defaultdict(lambda:[0,0.0,0.0])
tot=0.0; th=0.0
for l in open(fn):
    r=l.split(); g=int(r[0]); rho=float(r[4]); hl=float(r[5])
    dig=[]; x=g
    while x: dig.append(x%q); x//=q
    w=sum(1 for c in range(q) if ev(dig,c)==0)
    G=grp[w]; G[0]+=1; G[1]+=rho; G[2]+=hl; tot+=rho; th+=hl
print(fn,"sum rho",tot,"sum hl",th)
for w in sorted(grp):
    c,R,H=grp[w]; print("  omega_lin %d: shifts %7d  share of HL4 %.4f  share of residual %.4f  local ratio rho/hl (units of total rho/hl) %+.3f"%(w,c,H/th,R/tot,(R/H)/(tot/th)))
