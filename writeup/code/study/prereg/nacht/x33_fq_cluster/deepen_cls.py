import sys, math
# rows: g degclass S A rho hl lin   (monic g only; rho,hl,lin already summed over the 2 associates)
q=3
Ival={7:312,9:2184,11:16104}
def roots(g):
    dig=[]; x=g
    while x: dig.append(x%q); x//=q
    k=0
    for c in range(q):
        v=0
        for d in reversed(dig): v=(v*c+d)%q
        if v==0: k+=1
    return k
B=64
res={}
for n in (7,9,11):
    N=q**n; I=Ival[n]; base=I*I/N
    R=[[0.0]*B for _ in range(4)]; WP=[0.0]*4; WH=[0.0]*4; E2=[0.0]*4; cnt=[0]*4
    for l in open('rows_3_%d.txt'%n):
        r=l.split(); g=int(r[0]); S=float(r[2]); A=float(r[3]); rho=float(r[4]); hl=float(r[5])
        k=roots(g); b=(g*2654435761>>7)%B
        R[k][b]+=rho; WP[k]+=2*base*S; WH[k]+=hl; E2[k]+=2*(A-base*S); cnt[k]+=1
    tot=sum(sum(x) for x in R); sWP=sum(WP); sWH=sum(WH)
    print("n=%d  N=%d I=%d  phi_total=%.4f  r_K=%.3f  sumWP/I^2=%.4f"%(n,N,I,-tot/sWP,N*tot/sWH,sWP/I**2))
    print("  k  #g     share_P (C(3,k)/8)  share_H (C(3,k)2^k/27)   phi_k +- sd      rK_k(HL4 units) +- sd   sumE/base  (sumE)^2/(#g I^2)")
    for k in range(4):
        s=sum(R[k]); m=s/B; sd=math.sqrt(sum((v-m)**2 for v in R[k])/(B-1)*B)
        print("  %d %5d   %.4f (%.4f)        %.4f (%.4f)        %+.4f +- %.4f   %+.3f +- %.3f   %+.3f  %.1e"%(k,cnt[k],WP[k]/sWP,math.comb(3,k)/8,WH[k]/sWH,math.comb(3,k)*2**k/27,-s/WP[k],sd/WP[k],N*s/WH[k],N*sd/WH[k],E2[k]/base,E2[k]**2/cnt[k]/I**2))
        res[(n,k)]=(s,sd,WP[k],WH[k])
# two-parameter fit rho_k(n) = -a WP - b WH, weighted by block sd, over all n,k
import numpy as np
X=[];y=[];w=[]
for (n,k),(s,sd,wp,wh) in res.items():
    X.append([-wp,-wh]); y.append(s); w.append(1/sd)
X=np.array(X); y=np.array(y); w=np.array(w)
Xw=X*w[:,None]; yw=y*w
coef,_,_,_=np.linalg.lstsq(Xw,yw,rcond=None)
cov=np.linalg.inv(Xw.T@Xw)
chi2=((Xw@coef-yw)**2).sum()
print("fit rho = -a*Poisson_weight - b*HL4_weight over 12 points: a=%.4f+-%.4f  b=%.5f+-%.5f  chi2=%.1f on 10 dof"%(coef[0],math.sqrt(cov[0,0]),coef[1],math.sqrt(cov[1,1]),chi2))
for name,col in (("Poisson only",0),("HL4 only",1)):
    c,_,_,_=np.linalg.lstsq(Xw[:,[col]],yw,rcond=None); print("  %s: coef=%.5f chi2=%.1f on 11 dof"%(name,c[0],((Xw[:,[col]]@c-yw)**2).sum()))
# rescaled: c units. rho_k N/HL4 = -a (N WP_k/HL4) - b (N WH_k/HL4)  -> a = phi, b = fraction of HL4
HL4={7:6011669.41229495,9:None,11:None}
X=[];y=[];w=[]
for (n,k),(s,sd,wp,wh) in res.items():
    tH=sum(v[3] for (nn,kk),v in res.items() if nn==n)
    X.append([-wp/tH,-wh/tH]); y.append(s/tH); w.append(tH/sd)
X=np.array(X); y=np.array(y); w=np.array(w); Xw=X*w[:,None]; yw=y*w
coef,_,_,_=np.linalg.lstsq(Xw,yw,rcond=None); cov=np.linalg.inv(Xw.T@Xw)
print("c-unit fit: phi(Poisson) a=%.4f+-%.4f  HL4-fraction b=%.5f+-%.5f  chi2=%.1f on 10 dof"%(coef[0],math.sqrt(cov[0,0]),coef[1],math.sqrt(cov[1,1]),((Xw@coef-yw)**2).sum()))
# flat-phi chi2 per n and class-3 pooled
for n in (7,9,11):
    pts=[(res[(n,k)][0]/res[(n,k)][2],res[(n,k)][1]/res[(n,k)][2]) for k in range(4)]
    tot=sum(res[(n,k)][0] for k in range(4))/sum(res[(n,k)][2] for k in range(4))
    print("n=%d flat chi2 = %.1f on 3 dof"%(n,sum(((p-tot)/s)**2 for p,s in pts)))
num=sum(-res[(n,3)][0]/res[(n,3)][2]/(res[(n,3)][1]/res[(n,3)][2])**2 for n in (7,9,11)); den=sum(1/(res[(n,3)][1]/res[(n,3)][2])**2 for n in (7,9,11))
print("class 3 pooled phi_3 = %.4f +- %.4f"%(num/den,den**-0.5))
num=sum(-res[(n,k)][0]/res[(n,k)][2]/(res[(n,k)][1]/res[(n,k)][2])**2 for n in (7,9,11) for k in range(3)); den=sum(1/(res[(n,k)][1]/res[(n,k)][2])**2 for n in (7,9,11) for k in range(3))
print("classes 0-2 pooled phi = %.4f +- %.4f"%(num/den,den**-0.5))
# well-conditioned: everything in units of I^2 per n; a = phi, b = coefficient of (HL4 share) in units of I^2
rows=[]
for (n,k),(s,sd,wp,wh) in res.items():
    I2=Ival[n]**2; tH=sum(v[3] for (nn,kk),v in res.items() if nn==n)
    rows.append((-wp/I2,-wh/tH,s/I2,sd/I2))
X=np.array([[r[0],r[1]] for r in rows]); y=np.array([r[2] for r in rows]); w=1/np.array([r[3] for r in rows])
Xw=X*w[:,None]; yw=y*w; coef,_,_,_=np.linalg.lstsq(Xw,yw,rcond=None); cov=np.linalg.inv(Xw.T@Xw)
print("I^2-unit fit: a(phi)=%.4f+-%.4f  b(I^2 x HL4 share)=%.4f+-%.4f  chi2=%.1f on 10 dof"%(coef[0],cov[0,0]**.5,coef[1],cov[1,1]**.5,((Xw@coef-yw)**2).sum()))
for name,col in (("Poisson only",0),("HL4 only",1)):
    c,_,_,_=np.linalg.lstsq(Xw[:,[col]],yw,rcond=None); print("  %s: coef=%.4f chi2=%.1f on 11 dof"%(name,c[0],((Xw[:,[col]]@c-yw)**2).sum()))
