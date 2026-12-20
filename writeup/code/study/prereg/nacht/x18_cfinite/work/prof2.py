import math
from wzero import *
X1='/home/bas/tien-experimenten/nacht/x1_integers/'
def ld(k):
    x=2**k;eb={};st={};hd={}
    for l in open(X1+f"train/e{k}.txt"):
        a=l.split()
        if a and a[0]=='bin':eb[int(a[1])]=list(map(float,a[2:]))
    for l in open(X1+f"train/hs{k}.txt"):
        a=l.split()
        if a and a[0]=='stratum':st[int(a[1])]=(float(a[2]),float(a[3]))
        elif len(a)==2:
            try:hd[a[0]]=float(a[1])
            except:pass
    bw={}
    for l in open(f"bw{k}.txt"):
        a=l.split();bw[int(a[0])]=list(map(float,a[1:]))
    return x,eb,st,hd,bw
def Ibin(bb,W,nsub=40):
    return sum(I((bb+(j+0.5)/nsub)/32,W)/(1-(bb+(j+0.5)/nsub)/32)**2 for j in range(nsub))/nsub
Iz=[Ibin(k,W_zero) for k in range(32)]
def wfit(y,f,s):
    a=sum(u*v/e**2 for u,v,e in zip(y,f,s))/sum(v*v/e**2 for v,e in zip(f,s))
    chi=sum(((u-a*v)/e)**2 for u,v,e in zip(y,f,s));sa=1/math.sqrt(sum(v*v/e**2 for v,e in zip(f,s)))
    return a,sa,chi
def wfit2(y,f1,f2,s):
    a11=sum(u*u/e**2 for u,e in zip(f1,s));a22=sum(u*u/e**2 for u,e in zip(f2,s));a12=sum(u*v/e**2 for u,v,e in zip(f1,f2,s))
    b1=sum(u*v/e**2 for u,v,e in zip(f1,y,s));b2=sum(u*v/e**2 for u,v,e in zip(f2,y,s));det=a11*a22-a12*a12
    A=(a22*b1-a12*b2)/det;B=(-a12*b1+a11*b2)/det
    chi=sum(((u-A*p-B*q)/e)**2 for u,p,q,e in zip(y,f1,f2,s));return A,B,chi
for k in range(18,23):
    x,eb,st,hd,bw=ld(k)
    d4=[bw[b][0]*st[b][0] for b in range(32)];se=[abs(bw[b][0]*st[b][1]) for b in range(32)]
    chk=sum(d4)/hd['d4_est']-1
    res=[];sig=[];fz=[];fu=[];fw=[];Dt=0;W1=0
    for b in range(32):
        E2,S2W2,D=eb[b];n3=bw[b][2];Dt+=D
        res.append(E2-D-n3-d4[b]);sig.append(math.sqrt(se[b]**2+(0.0*D)**2))
        fz.append(S2W2*Iz[b]/x);fu.append(S2W2*8*1.207546365655439/x);fw.append(2*S2W2/(x*(1-(b+0.5)/32)))
    az,saz,cz=wfit(res,fz,sig);au,sau,cu=wfit(res,fu,sig);aw,saw,cw=wfit(res,fw,sig)
    A,B,c2=wfit2(res,fz,fw,sig)
    lo=sum(res[:16])/sum(fz[:16]);hi=sum(res[16:])/sum(fz[16:])
    print(f"k={k} sum-check {chk:+.1e} | window A={az:.3f}+-{saz:.3f} chi2={cz:6.1f} | uniform A={au:.3f} chi2={cu:6.1f} | W1-form c={aw:.3f} chi2={cw:6.1f} | A_win(h<x/2)={lo:.3f} A_win(h>x/2)={hi:.3f} | win+W1: A={A:.3f} Bw={B:+.3f} chi2={c2:.1f} (n=32)")
