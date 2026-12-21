import sys, cmath
from harness import *
G=np.loadtxt("zeros.txt")
def coeffs(M,r):
    """kernel k(t)=sinc(pi t/M) prod_j sin(pi(t-a_j)/M)/sin(-pi a_j/M); returns dict s->c_s (k's periodic factor = sum c_s e^{i pi t s/M})"""
    cls=[c for c in range(M) if math.gcd(c,M)==1]
    offs=[(c-r)%M for c in cls if c!=r%M]
    poly={0:1+0j}
    for a in offs:
        ph=cmath.exp(-1j*math.pi*a/M); norm=2j*math.sin(-math.pi*a/M)
        new={}
        for s,c in poly.items():
            new[s+1]=new.get(s+1,0)+c*ph/norm
            new[s-1]=new.get(s-1,0)-c/ph/norm
        poly=new
    return poly,len(cls)
def kern(M,r,t):
    cls=[c for c in range(M) if math.gcd(c,M)==1]
    v=1.0 if t==0 else math.sin(math.pi*t/M)/(math.pi*t/M)
    for c in cls:
        a=(c-r)%M
        if a: v*=math.sin(math.pi*(t-a)/M)/math.sin(-math.pi*a/M)
    return v
CO={}
def lam_hat(n,M,correct=True):
    r=n%M
    if (M,r) not in CO: CO[(M,r)]=coeffs(M,r)
    poly,phi=CO[(M,r)]
    L=math.log(n); top=phi*math.pi*n/M
    g=G[G<=top]
    if top>G[-1]: return None
    band=np.floor(g*M/(math.pi*n)/2).astype(int)*2+1      # odd s with |g/n - pi s/M| <= pi/M
    cs=np.array([poly.get(-int(sv),0) for sv in band])    # K(omega)=M*c_{-s}
    ph=np.exp(1j*g*L)
    K0=M*poly.get(1,0).real
    v=K0-(2/math.sqrt(n))*M*float(np.real(ph*cs).sum())
    if correct:
        for q in [x for x in SMALL if M%x==0]:
            m=q
            while m<=8*n:
                if m!=n: v-=math.log(q)*kern(M,r,m-n)
                m*=q
    return v
def lam(n):
    for q in PR:
        if q*q>n: return math.log(n)
        if n%q==0:
            m=n
            while m%q==0: m//=q
            return math.log(int(q)) if m==1 else 0.0
for M in (2,6,30,210):
    for lo,hi in ((100,1000),(2000,3000),(5000,6000),(10000,11000)):
        err=tot=0; se=0.0; skipped=False; bad=[]
        for n in range(lo,hi+1):
            if math.gcd(n,M)!=1: continue
            v=lam_hat(n,M)
            if v is None: skipped=True; break
            t=lam(n); tot+=1; se+=(v-t)**2
            if (v>0.75*math.log(n))!=bool(SV[n]):
                err+=1
                if len(bad)<4: bad.append(f"{n}:{v/math.log(n):.2f}")
        frac=sum(1 for c in range(M) if math.gcd(c,M)==1)/M
        if skipped or not tot: print(f"M={M:4d} {lo}-{hi}: needs zeros beyond {G[-1]:.0f} (top = {frac:.3f} pi n)"); continue
        print(f"M={M:4d} {lo}-{hi}: zeros to {frac:.3f}*pi*n = {frac*math.pi*hi:6.0f} ({(G<=frac*math.pi*hi).sum():5d} zeros) candidates {tot:4d} errors {err:3d} rms {math.sqrt(se/tot):.3f} {' '.join(bad)}")
