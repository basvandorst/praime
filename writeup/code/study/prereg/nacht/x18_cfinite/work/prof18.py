import math,sys
from wzero import *
X1='/home/bas/tien-experimenten/nacht/x1_integers/'
def load(k):
    x=2**k;eb={};hb={}
    for l in open(X1+f"train/e{k}.txt"):
        a=l.split()
        if a and a[0]=='bin':eb[int(a[1])]=list(map(float,a[2:]))
    for l in open(X1+f"train/h{k}.txt"):
        a=l.split()
        if a and a[0]=='hbin':hb[int(a[1])]=list(map(float,a[2:]))
    return x,eb,hb
def Ibin(b,W,nsub=50):
    return sum(I((b+(j+0.5)/nsub)/32,W)/(1-(b+(j+0.5)/nsub)/32)**2 for j in range(nsub))/nsub
Wu=lambda a,c:b*(c-a)**2
Iz=[Ibin(k,W_zero) for k in range(32)]
Ia=[Ibin(k,lambda a,c:W_zero(a,c,False)) for k in range(32)]
Iu=[Ibin(k,Wu) for k in range(32)]
def fit1(y,f):
    a=sum(u*v for u,v in zip(y,f))/sum(v*v for v in f);r=[u-a*v for u,v in zip(y,f)];return a,math.sqrt(sum(t*t for t in r)/len(r))
print("per-bin profile at 2^k (X1 exact per-bin HL): coefficient A (theory 1) and rms/D*32")
for k in range(12,19):
    x,eb,hb=load(k);res=[];fz=[];fu=[];fw=[];fa=[];Dt=0
    for bb in range(32):
        E2,S2W2,D=eb[bb];d4,n3=hb[bb];Dt+=D
        res.append(E2-D-n3-d4);fz.append(S2W2*Iz[bb]/x);fa.append(S2W2*Ia[bb]/x);fu.append(S2W2*Iu[bb]/x);fw.append(2*S2W2/(x*(1-(bb+0.5)/32)))
    az,rz=fit1(res,fz);aa,ra=fit1(res,fa);au,ru=fit1(res,fu);aw,rw=fit1(res,fw)
    print(f"k={k}: window+zeros A={az:.3f} rms={rz/Dt*32:.5f} | window arith-only A={aa:.3f} rms={ra/Dt*32:.5f} | uniform(X16) A={au:.3f} rms={ru/Dt*32:.5f} | W1-form c={aw:.3f} rms={rw/Dt*32:.5f}")
print("theory I(theta)/(1-theta)^2 by bin (window+zeros vs uniform 8b):")
print(' '.join(f"{v:.2f}" for v in Iz[::4]),'|',f"{8*b:.2f}")
