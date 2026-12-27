from fractions import Fraction as Fr
import math, json
def run(Y, npieces=25):
    x0=math.isqrt(Y); out=[]; done=0
    while done<npieces:
        l1=round((x0**4/Y)**(1/3))
        if l1>=20:
            ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell))); D=x0**3
            Sm=[]; Sp=[]
            for t in range(ell):
                r=(Y*(x0*x0-x0*t+t*t))%D
                if M*r<D: Sm.append(r)
                elif M*(D-r)<D: Sp.append(D-r)
            nS=len(Sm)+len(Sp)
            E=Fr(sum(Sm)-sum(Sp), D)           # exact
            row={"x0":x0,"ell":ell,"M":M,"nS":nS,"absE":float(abs(E)),"J":{}}
            for J in (1,2,3,4,5,6,8):
                # subinterval index j = floor(r*M*J/D)  for r in [0, D/M)
                Eh=Fr(0)
                for r in Sm: Eh += Fr(2*((r*M*J)//D)+1, 2*M*J)
                for r in Sp: Eh -= Fr(2*((r*M*J)//D)+1, 2*M*J)
                diff=abs(E-Eh); bound=Fr(nS,2*M*J)
                row["J"][J]={"diff":float(diff),"bound":float(bound),"ok":bool(diff<=bound)}
            out.append(row); done+=1
        x0+=max(l1,1)
    return out
res={}
for Y,lab in ((10**8,"1e8"),(10**10,"1e10"),(44905613779,"heldout")):
    P=run(Y); res[lab]=P
    viol=sum(1 for p in P for J in p["J"] if not p["J"][J]["ok"])
    print("%-8s pieces=%d  P1 violations=%d  max|E|=%.4f" % (lab,len(P),viol,max(p["absE"] for p in P)))
    for J in (1,2,3,4,5):
        m=max(p["J"][J]["diff"] for p in P); nf=sum(1 for p in P if p["J"][J]["diff"]>=0.5)
        print("     J=%d  max|E-Ehat|=%.4f  max bound=%.3f  pieces with |E-Ehat|>=1/2: %d"
              %(J,m,max(p["J"][J]["bound"] for p in P),nf))
    Jmin=next((J for J in (1,2,3,4,5,6,8) if all(p["J"][J]["diff"]<0.5 for p in P)), None)
    print("     J_min =", Jmin)
json.dump(res, open("br3.json","w"))
