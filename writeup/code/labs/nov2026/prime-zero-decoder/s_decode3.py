import sys, itertools, time
from s_decode2 import *
def decode3(lo,hi,Om,cand,J=12,P=1500,scut=1.0,wdecay=0.0,step=0.5,oracle=False):
    kind="flat"
    if Om*(hi+8*J+10)>G[-1]: return None
    xs=np.arange(max(2.5,lo-6),hi+8*J+10,0.5); E=Ehat(xs,Om,kind); x0=xs[0]
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float)
    cands=[m for m in range(lo,hi+8*J+40) if cand(m)]
    dec={}; errs=tot=0; ci=0; bad=[]
    while ci<len(cands) and cands[ci]<=hi:
        win=cands[ci:ci+J]; end=win[0]+scut*(win[-1]-win[0])
        S=np.arange(max(2.5,win[0]-3),end+0.01,step)
        ms=np.arange(max(2,int(win[0]-P)),int(win[-1]+P)); fill=np.ones(len(ms))
        for k,m in enumerate(ms):
            m=int(m)
            if m<win[0]: fill[k]=lam_true(m) if (oracle or m not in dec) else dec[m]
            elif m<=win[-1]: fill[k]=0.0 if cand(m) else lam_true(m)
        base=np.array([E[int(round((x-x0)*2))]-(fill*R(x,ms,Om,kind)).sum() for x in S])
        A=np.array([[math.log(c)*R(x,c,Om,kind) for x in S] for c in win])
        w=np.exp(-wdecay*(S-win[0]))
        b=combos[np.argmin((((combos@A-base)**2)*w).sum(axis=1))]
        c=win[0]; t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t
        else:
            dec[c]=math.log(c)*b[0]; tot+=1
            if (b[0]==1)!=bool(SV[c]): errs+=1; bad.append(c)
        ci+=1
    return errs,tot,bad
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="probe":
        for cn,f in (("odd",0.2),("odd",0.167),("coprime30",0.133),("coprime30",0.1)):
            for kw in (dict(),dict(oracle=True),dict(scut=0.6),dict(wdecay=0.1),dict(wdecay=0.25),dict(P=4000),dict(J=14,wdecay=0.15,P=3000)):
                r=decode3(5000,5600,f*math.pi,CANDS[cn],**kw)
                print(f"{cn:10s} {f:.3f} pi n {str(kw):40s} errors {r[0]:3d} of {r[1]}  first misses {r[2][:6]}",flush=True)
    else:
        cn=sys.argv[2]; f=float(sys.argv[3]); kw=eval(sys.argv[4]) if len(sys.argv)>4 else {}
        for lo,hi in ((5,600),(1000,1600),(2000,2600),(5000,5600),(8000,8600),(11000,11600)):
            r=decode3(lo,hi,f*math.pi,CANDS[cn],**kw)
            print(f"{cn} {f:.3f} pi n {kw} {lo}-{hi}: "+("needs more zeros" if r is None else f"errors {r[0]} of {r[1]} {r[2][:8]}"),flush=True)
