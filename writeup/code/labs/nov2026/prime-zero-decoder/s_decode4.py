import sys, itertools, time
from harness import *
from s_decode2 import lam_true, CANDS
G=np.loadtxt("zeros.txt")
def kern(beta):
    """zero weights with a cosine roll-off over the top part of the band; returns (w(r), k(z), K0factor) with r=gamma/T, z=T_x*t"""
    W=1/(1+beta)
    def w(r):
        out=np.ones_like(r)
        if beta>0:
            m=r>(1-beta)*W
            out[m]=0.5*(1+np.cos(np.pi*(r[m]-(1-beta)*W)/(2*beta*W)))
        return out
    def k(z):
        zz=W*z; s=np.sinc(zz/np.pi)
        if beta==0: return s
        den=1-(2*beta*zz/np.pi)**2
        den=np.where(np.abs(den)<1e-9,1e-9,den)
        return s*np.cos(beta*zz)/den
    return w,k,math.pi/W
def decode4(lo,hi,Om,cand,beta=0.0,J=12,P=1500,wdecay=0.25,oracle=False,step=0.5):
    w,k,K0=kern(beta)
    if Om*(hi+8*J+10)>G[-1]: return None
    def Eh(x):
        T=Om*x; g=G[G<=T]
        return (K0/Om)*(1-2*(w(g/T)*np.cos(g*math.log(x))).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    combos=np.array(list(itertools.product((0,1),repeat=J)),dtype=float)
    cands=[m for m in range(lo,hi+8*J+40) if cand(m)]
    dec={}; errs=tot=0; ci=0; bad=[]; Ecache={}
    while ci<len(cands) and cands[ci]<=hi:
        win=cands[ci:ci+J]
        S=np.arange(max(3.0,win[0]-3),win[-1]+0.01,step)
        ms=np.arange(max(2,int(win[0]-P)),int(win[-1]+P)); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<win[0]: fill[kk]=lam_true(m) if (oracle or m not in dec) else dec[m]
            elif m<=win[-1]: fill[kk]=0.0 if cand(m) else lam_true(m)
        for x in S:
            if x not in Ecache: Ecache[x]=Eh(float(x))
        base=np.array([Ecache[x]-(fill*R(x,ms)).sum() for x in S])
        A=np.array([[math.log(c)*R(x,c) for x in S] for c in win])
        wt=np.exp(-wdecay*(S-win[0]))
        b=combos[np.argmin((((combos@A-base)**2)*wt).sum(axis=1))]
        c=win[0]; t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t
        else:
            dec[c]=math.log(c)*b[0]; tot+=1
            if (b[0]==1)!=bool(SV[c]): errs+=1; bad.append(c)
        ci+=1
    return errs,tot,bad
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="taper":
        for cn,f in (("odd",0.2),("odd",0.167),("odd",0.133),("coprime30",0.1),("coprime30",0.08)):
            for beta in (0.0,0.1,0.25,0.5):
                for wd in (0.0,0.25):
                    r=decode4(5000,5600,f*math.pi,CANDS[cn],beta=beta,wdecay=wd)
                    print(f"{cn:10s} {f:.3f} pi n  roll-off {beta:.2f} sample decay {wd:.2f}: errors {r[0]:3d} of {r[1]}  {r[2][:5]}",flush=True)
    else:
        cn=sys.argv[2]; f=float(sys.argv[3]); beta=float(sys.argv[4]); wd=float(sys.argv[5])
        for lo,hi in ((5,600),(1000,1600),(2000,2600),(5000,5600),(8000,8600),(11000,11600),(14000,14600)):
            r=decode4(lo,hi,f*math.pi,CANDS[cn],beta=beta,wdecay=wd)
            print(f"{cn} {f:.3f} pi n roll-off {beta} decay {wd} {lo}-{hi}: "+("needs more zeros than the 10000 we have" if r is None else f"errors {r[0]} of {r[1]} {r[2][:8]}"),flush=True)
