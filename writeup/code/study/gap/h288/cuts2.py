import math, json
# Self-consistent C=1/2 cut: l = l1^(6/7), and then eps_max = (l/l1)^3 = l1^(-3/7) = 1/sqrt(l).
# So the table's operating point is M = sqrt(l) exactly.  Verify that identity, then test F<=S and |E|.
print("identity eps_max = 1/sqrt(l_M) at the self-consistent cut:")
for Y in (10**8,10**10,311820749833):
    x0=math.isqrt(Y); l1=(x0**4/Y)**(1/3); lM=l1**(6/7)
    print("   Y=%-13d l1=%7.1f lM=%7.1f  eps_max=(lM/l1)^3=%.5f  1/sqrt(lM)=%.5f  M=sqrt(lM)=%.2f"
          %(Y,l1,lM,(lM/l1)**3,1/math.sqrt(lM),math.sqrt(lM)))
def run(Y,lab,npc=25):
    x0=math.isqrt(Y); SL=0; nF=0; nFS=0; nS=0; absE=[]; ratios=[]
    done=0
    while done<npc:
        l1=round((x0**4/Y)**(1/3))
        if l1>=20:
            ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell))); D=x0**3
            S=set(); F=set(); sm=0; sp=0; nm=0; npl=0
            for t in range(ell):
                r=(Y*(x0*x0-x0*t+t*t))%D
                if M*r<D: S.add(t); nm+=1; sm+=r
                elif M*(D-r)<D: S.add(t); npl+=1; sp+=(D-r)
                if r*(x0+t) < Y*t**3: F.add(t)
            SL+=ell; nF+=len(F); nFS+=len(F-S); nS+=len(S)
            absE.append(abs(sm-sp)/D); ratios.append(len(S)*M/(2.0*ell))
            done+=1
        x0+=max(l1,1)
    fr=sum(1 for v in absE if v>=0.5)/len(absE)
    print("  %-22s sum l=%7d |S|=%6d |F|=%5d |F\\S|=%5d | max|E|=%.4f med|E|=%.4f frac>=0.5=%.3f | max |S|M/(2l)=%.3f"
          %(lab,SL,nS,nF,nFS,max(absE),sorted(absE)[len(absE)//2],fr,max(ratios)))
    return dict(suml=SL,nS=nS,nF=nF,nFS=nFS,maxE=max(absE),frac=fr,maxratio=max(ratios))
print("\nAt the table's own operating point M = sqrt(l), self-consistent cut:")
out={}
for Y,lab in ((10**8,"1e8"),(10**10,"1e10")): out[lab]=run(Y,lab)
out["heldout"]=run(311820749833,"heldout 311820749833")
json.dump(out,open("cuts2.json","w"),indent=1)
