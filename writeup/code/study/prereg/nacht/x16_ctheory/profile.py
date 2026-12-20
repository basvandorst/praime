import math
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
def ls1(y,f):
    a=sum(u*v for u,v in zip(y,f))/sum(v*v for v in f);r=[u-a*v for u,v in zip(y,f)]
    return a,math.sqrt(sum(t*t for t in r)/len(r))
for k in range(12,19):
    x,eb,hb=load(k)
    res=[];fw=[];fr=[];Dt=0
    for b in range(32):
        E2,S2W2,D=eb[b];d4,n3=hb[b];Dt+=D
        wb=x*(1-(b+0.5)/32)
        res.append(E2-D-n3-d4);fw.append(2*S2W2/wb);fr.append(S2W2/x)
    aw,rw=ls1(res,fw);ar,rr=ls1(res,fr)
    lo=sum(res[:16]);hi=sum(res[16:])
    pw=sum(fw[:16])/sum(fw[16:]);pr=sum(fr[:16])/sum(fr[16:])
    print(f"k={k}: W1-form c={aw:.3f} rms={rw/Dt*32:.5f} | rel-form coef={ar:.3f} (my model 8b={8*1.207546:.3f}) rms={rr/Dt*32:.5f} | res low-h/high-h ratio={lo/hi:.3f}  W1-form predicts {pw:.3f}, rel-form {pr:.3f}")
print("two-component fits res = A*S2W2/x + Bw*2*S2W2/w")
for k in range(12,19):
    x,eb,hb=load(k)
    res=[];fw=[];fr=[];Dt=0
    for b in range(32):
        E2,S2W2,D=eb[b];d4,n3=hb[b];Dt+=D
        wb=x*(1-(b+0.5)/32)
        res.append(E2-D-n3-d4);fw.append(2*S2W2/wb);fr.append(S2W2/x)
    s11=sum(a*a for a in fr);s22=sum(a*a for a in fw);s12=sum(a*b for a,b in zip(fr,fw))
    y1=sum(a*b for a,b in zip(fr,res));y2=sum(a*b for a,b in zip(fw,res))
    det=s11*s22-s12*s12;A=(s22*y1-s12*y2)/det;Bw=(-s12*y1+s11*y2)/det
    r=[u-A*a-Bw*b for u,a,b in zip(res,fr,fw)]
    print(f"k={k}: A={A:.3f} Bw={Bw:+.3f} rms={math.sqrt(sum(t*t for t in r)/32)/Dt*32:.5f}  total c={(A*sum(fr)+Bw*sum(fw))/sum(fw):.3f}  rel-only total c={9.660*sum(fr)/sum(fw):.3f}")
