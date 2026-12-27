from fractions import Fraction as Fr
import math
# Is Ehat(J=1) exactly -Delta/(2M)?  If so the corrected collapse is R(S) = (Delta/2)(1 - 1/M) + E'.
def check(Y,npieces=25):
    x0=math.isqrt(Y); done=0; bad=0; worst=0.0; worstR=0.0; n=0
    while done<npieces:
        l1=round((x0**4/Y)**(1/3))
        if l1>=20:
            ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell))); D=x0**3
            Sm=[];Sp=[]
            for t in range(ell):
                r=(Y*(x0*x0-x0*t+t*t))%D
                if M*r<D: Sm.append(r)
                elif M*(D-r)<D: Sp.append(D-r)
            Delta=len(Sp)-len(Sm); nS=len(Sm)+len(Sp)
            E=Fr(sum(Sm)-sum(Sp),D)
            Ehat1=Fr(len(Sm)-len(Sp),2*M)          # = -Delta/(2M)
            if Ehat1 != Fr(-Delta,2*M): bad+=1
            Ep=E-Ehat1
            # R(S) exactly, and the corrected one-integer prediction
            R=Fr(2*(sum(Sm)+sum([D-s for s in Sp]))-nS*D,2*D)
            # careful: R(S)=sum over S of (r_t/D - 1/2); for t in S_+ r_t = D - s
            R=Fr(sum(Sm)+sum(D-s for s in Sp),D)-Fr(nS,2)
            pred=Fr(Delta,2)*(1-Fr(1,M))
            if abs(Ep)>worst: worst=abs(Ep)
            if abs(R-pred)>worstR: worstR=abs(R-pred)
            n+=1; done+=1
        x0+=max(l1,1)
    print("  pieces=%d  Ehat1 != -Delta/(2M): %d   max|E'|=%.4f   max|R - (Delta/2)(1-1/M)|=%.4f"
          %(n,bad,float(worst),float(worstR)))
for Y,lab in ((10**8,"1e8"),(10**10,"1e10"),(44905613779,"heldout")):
    print(lab); check(Y)
