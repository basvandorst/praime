import sys,collections
fn=sys.argv[1]; q=int(sys.argv[2]); n=int(sys.argv[3]); N=q**n
rows=[l.split() for l in open(fn)]
tothl=sum(float(r[5]) for r in rows)
# group by S value (rounded) within top class and overall
grp=collections.defaultdict(lambda:[0,0.0,0.0,0.0])
for r in rows:
    g=int(r[0]); j=int(r[1]); S=float(r[2]); rho=float(r[4]); hl=float(r[5])
    key=(j>=n-2, round(S,4))
    G=grp[key]; G[0]+=1; G[1]+=rho; G[2]+=hl; G[3]+=rho*rho
print("top2cls S count contrib local sd_local")
for k in sorted(grp):
    c,rho,hl,sq=grp[k]
    if hl/tothl>0.004: print(k, c, "%.4f"%(N*rho/tothl), "%.3f"%(N*rho/hl), "%.3f"%(N*sq**0.5/hl))
