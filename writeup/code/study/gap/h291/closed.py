from fractions import Fraction as Fr
import math, json
def first_piece(Y):
    x0=math.isqrt(Y); l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7)))
    return x0, ell, max(2,round(math.sqrt(ell)))
res={}
for Y in (10**14,10**16,10**18,10**16+12345,10**16+1):
    x0,ell,M=first_piece(Y); D=x0**3; c=Y-x0*x0
    T=math.isqrt(x0//M)+1
    # P1 / P5: the explicit residue formula
    bad1=0
    for t in range(min(T,ell)):
        lhs=(Y*(x0*x0-x0*t+t*t))%D
        rhs=(x0*x0*(t*t+c) - c*x0*t + c*t*t) % D
        if lhs!=rhs: bad1+=1
    # P2: closed form for the forced part (c = 0 version plus polynomial corrections)
    Tf=min(T,ell)
    direct=sum(Fr((Y*(x0*x0-x0*t+t*t))%D, D)-Fr(1,2) for t in range(Tf))
    cf=(Fr((Tf-1)*Tf*(2*Tf-1),6*x0) - Fr(Tf,2)
        + Fr(c*Tf,x0) - Fr(c*(Tf-1)*Tf, 2*x0*x0) + Fr(c*(Tf-1)*Tf*(2*Tf-1), 6*x0**3))
    # P3: BR4 remainder on S_rest
    nm=npl=0; sm=0; sp=0; forced=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        inS = (M*r<D) or (M*(D-r)<D)
        if not inS: continue
        if t<Tf and M*r<D: forced+=1; continue      # drop the forced initial segment
        if M*r<D: nm+=1; sm+=r
        else: npl+=1; sp+=(D-r)
    nS=nm+npl; Epp=Fr(sm-sp,D)+Fr(npl-nm,2*M)
    res[str(Y)]=dict(x0=x0,ell=ell,M=M,c=c,T=Tf,bad1=bad1,
                     cf_ok=bool(cf==direct), cf=float(cf), direct=float(direct),
                     forced=forced,nSrest=nS,absEpp=float(abs(Epp)))
    print("Y=%-20d c=%-7d T=%5d  P1 fails=%d  closed form == direct: %s (%.4f)  |S_rest|=%5d  |E''|=%.4f"
          %(Y,c,Tf,bad1,cf==direct,float(direct),nS,float(abs(Epp))))
json.dump(res,open("closed.json","w"),indent=1)
