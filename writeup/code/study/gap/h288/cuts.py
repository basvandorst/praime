import math, json
# O1: the two cut lengths.  error-1: l1=(x0^4/Y)^(1/3).  error-1/M with M=l^C, C=1/2: l=(x0^4/Y)^(1/(3+C))=l1^(6/7)
print("O1 cut lengths at x0=sqrt(Y):")
for Y in (10**8,10**10,10**12,311820749833):
    x0=math.isqrt(Y); l1=(x0**4/Y)**(1/3); lM=l1**(6/7)
    print("  Y=%-14d l1=%8.1f  lM=%8.1f  l1/lM=%.3f  sqrt(l1)/sqrt(lM)=%.3f" % (Y,l1,lM,l1/lM,(l1/lM)**0.5))
# O2: is F a subset of S at each cut?
def sets(Y,x0,ell,M):
    D=x0**3; S=set(); F=set()
    for t in range(ell):
        N=Y*(x0*x0-x0*t+t*t); r=N%D
        if M*r<D or M*(D-r)<D: S.add(t)
        if r*(x0+t) < Y*t**3: F.add(t)
    return S,F
print("\nO2 / O1b: F versus S at both cuts (25 pieces each, exact integers):")
for Y,lab in ((10**8,"1e8"),(10**10,"1e10"),(311820749833,"heldout 311820749833")):
    x0=math.isqrt(Y); tot={"1":[0,0,0],"1/M":[0,0,0]}; npc=0
    while npc<25:
        l1=round((x0**4/Y)**(1/3))
        if l1>=20:
            M=max(2,int(round(4*math.sqrt(l1))))
            S,F=sets(Y,x0,l1,M); tot["1"][0]+=l1; tot["1"][1]+=len(F); tot["1"][2]+=len(F-S)
            lM=max(1,round(l1**(6/7)))
            S2,F2=sets(Y,x0,lM,M); tot["1/M"][0]+=lM; tot["1/M"][1]+=len(F2); tot["1/M"][2]+=len(F2-S2)
            npc+=1
        x0+=max(l1,1)
    for cut in ("1","1/M"):
        s=tot[cut]; print("  %-22s cut=%-4s sum l=%7d |F|=%6d |F|/l=%.4f |F\\S|=%6d" % (lab,cut,s[0],s[1],s[1]/s[0],s[2]))
