import math
F=lambda t: t*math.log(t) if t>0 else 0.0
def nvar(u):
    if u<0.5: return -(F(1-u)-F(u)-F(1-2*u))+2.4151*(4-6*u)
    return -(F(u)-F(1-u)-F(2*u-1))+2.4151*(2-2*u)
gs=lambda u:-(F(2-u)+F(u))
def integ(f,a,b,n=4000):
    h=(b-a)/n;return sum(f(a+(i+0.5)*h) for i in range(n))*h
def prof(nb):
    ed=[1-math.sqrt(1-k/nb) for k in range(nb+1)]
    z=[];g=[]
    for a,b in zip(ed,ed[1:]):
        w=integ(lambda u:2*(1-u),a,b)
        z.append(integ(nvar,a,b)/w);g.append(integ(gs,a,b)/w)
    return ed,z,g
def fit(y,z,g,s=None):
    n=len(y);s=s or [1]*n
    r=[yi-zi for yi,zi in zip(y,z)]
    w=[1/si**2 for si in s];sw=sum(w)
    mg=sum(wi*gi for wi,gi in zip(w,g))/sw;mr=sum(wi*ri for wi,ri in zip(w,r))/sw
    sgg=sum(wi*(gi-mg)**2 for wi,gi in zip(w,g))
    a=sum(wi*(gi-mg)*(ri-mr) for wi,gi,ri in zip(w,g,r))/sgg
    d=mr-a*mg
    chi=sum(wi*(ri-a*gi-d)**2 for wi,gi,ri in zip(w,g,r))
    return a,d,chi,1/math.sqrt(sgg)
ed,z4,g4=prof(4)
print('edges',[round(e,3) for e in ed]);print('zeta-mode band c',[round(v,3) for v in z4],'mean',round(sum(z4)/4,4));print('sum-channel unit',[round(v,4) for v in g4],'mean',round(sum(g4)/4,4))
cal=[3.894,3.378,2.767,2.037];scal=[0.054,0.026,0.031,0.018]
fr=[3.396,3.097,2.488,1.903];sfr=[0.158,0.133,0.104,0.089]
for nm,y,s in(('cal x 2^20..2^24 (ln x 15.25)',cal,scal),('fresh x 1.3e8..4.6e8 (ln x 19.2)',fr,sfr)):
    a,d,chi,se=fit(y,z4,g4,s)
    print(nm,'a_s %.3f +- %.3f  a_d %.3f  chi2 %.2f (2 dof)'%(a,se,d,chi),' model',[round(zi+a*gi+d,3) for zi,gi in zip(z4,g4)])
ed,z8,g8=prof(8)
p8=[3.363,3.219,2.721,2.235,2.078,1.819,1.810,1.688]
a,d,chi,se=fit(p8,z8,g8)
print('fresh 8 bands: a_s %.3f a_d %.3f rms %.3f'%(a,d,math.sqrt(chi/8)),' model',[round(zi+a*gi+d,2) for zi,gi in zip(z8,g8)],' zeta only',[round(v,2) for v in z8])
