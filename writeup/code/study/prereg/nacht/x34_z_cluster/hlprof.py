import math,itertools
G=0.5772156649015329;TWOB=G+math.log(2*math.pi)
PRODINF=1.150480772355338
def F(t):return t*math.log(t) if t>1e-300 else 0.0
def gb(u,s):
    return 2*(1-u)+(2*s*(1-2*u) if u<0.5 else 0.0)
def gj(u,s):
    if u<0.5:return -F(u)-F(1-u)+s*(2*F(1-u)-F(1-2*u))
    return -F(u)-F(1-u)+s*(2*F(u)-F(2*u-1))
def odd_primes(W):
    ps=[];p=3;w=W
    while w%2==0:w//=2
    while w>1:
        if w%p==0:
            ps.append(p)
            while w%p==0:w//=p
        p+=2
    return ps
def modes(W):
    ps=odd_primes(W);out=[]
    prod=1.0
    for p in ps:prod*=1+1/(p-1)**3
    out.append((prod,-TWOB,1,1.0,0.0))
    for k in range(1,len(ps)+1):
        for c in itertools.combinations(ps,k):
            q=1;w=1.0;ns=1
            for p in c:
                q*=p;w*=p/((p-1)**3+1);ns*=(p-2)
            rest=1.0
            for p in ps:
                if p not in c:rest*=1+1/(p-1)**3
            ne=(ns+(-1)**k)/2;no=(ns-(-1)**k)/2
            beta=math.log(q)-TWOB
            out.append((w*rest,beta,0,ne,no))
    return out
def v_hl(W,u):
    t=0.0
    for wt,beta,princ,ne,no in modes(W):
        if princ:t+=wt*(beta*gb(u,1)+gj(u,1))
        else:t+=wt*(ne*(beta*gb(u,1)+gj(u,1))+no*(beta*gb(u,-1)+gj(u,-1)))
    return t
def binvals(W,nb=32,sub=40):
    ms=modes(W);res=[]
    for b in range(nb):
        s=0.0
        for k in range(sub):
            u=(b+(k+0.5)/sub)/nb
            for wt,beta,princ,ne,no in ms:
                if princ:s+=wt*(beta*gb(u,1)+gj(u,1))
                else:s+=wt*(ne*(beta*gb(u,1)+gj(u,1))+no*(beta*gb(u,-1)+gj(u,-1)))
        res.append(s/sub/nb)
    return res
def wshare(b,nb=32):return (1-b/nb)**2-(1-(b+1)/nb)**2
BANDS=[(0,4),(4,9),(9,16),(16,32)]
def band_c(W):
    v=binvals(W)
    return [-sum(v[a:b])/(PRODINF*sum(wshare(i) for i in range(a,b))) for a,b in BANDS],-sum(v)/PRODINF
if __name__=='__main__':
    for W in (2,6,30,210,2310,30030):
        bc,t=band_c(W)
        print(W,'-HL[L^2]/W1 bands',[round(x,3) for x in bc],'total',round(t,4))
