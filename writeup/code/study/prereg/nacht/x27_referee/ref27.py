import math,json,os,sys
N='/home/bas/tien-experimenten/nacht/'
X23=N+'x23_crace/'
X15=N+'x15_denoise/'
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try:d[a[0]]=float(a[1])
            except ValueError:pass
    return d
def efile(x):
    e=int(round(math.log2(x)))
    c=[]
    if 2**e==x:c+=[N+f'x1_integers/train/e{e}.txt',N+f'x1_integers/blind/e{e}.txt']
    c+=[N+f'x1_integers/blind2/e{x}.txt',N+f'x5_cdecay/data/e{x}.txt',N+f'x14_c3more/data/e{x}.txt']
    for p in c:
        if os.path.exists(p):return p
def dth(x):
    L=math.log(x);s2=x*L-x-math.log(2)**2*math.floor(math.log2(x));s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
C4=0.307494878758893163971500197690
TRAIN=[2**e for e in range(20,26)]+[10**7,2*10**7,3*10**7,2**26,10**8,2**27,2**28,340000000,430000000,2**29]
TRAIN.sort()
tr=[]
for x in TRAIN:
    e=rd(efile(x));l=rd(X15+f'lin_train/l{x}_2310.txt');D=e['diag']
    tr.append(dict(x=x,D=D,k=e['kappa'],r=l['sumElin2']/x**2))
ks=[t['r'] for t in tr];n=len(ks);K=sum(ks)/n;sd=math.sqrt(sum((v-K)**2 for v in ks)/(n-1))
print(f"training K = {K:.10f} (frozen 1.8246993251660262), sd {sd:.3f}, naive se {sd/math.sqrt(n):.3f}, n {n}")
for t in tr:print(f"  {t['x']:>10} V D/x^2 = {t['r']:.3f}")
L=[math.log(t['x']) for t in tr];mL=sum(L)/n
b=sum((a-mL)*(v-K) for a,v in zip(L,ks))/sum((a-mL)**2 for a in L)
res=[v-K-b*(a-mL) for a,v in zip(L,ks)];sb=math.sqrt(sum(r*r for r in res)/(n-2)/sum((a-mL)**2 for a in L))
print(f"trend of V D/x^2 in log x: slope {b:+.4f} +- {sb:.4f} per unit log x")
srt=sorted(ks);print(f"median {srt[n//2-1]/2+srt[n//2]/2:.3f}  min {srt[0]:.3f} max {srt[-1]:.3f}")
lag=sum((ks[i]-K)*(ks[i+1]-K) for i in range(n-1))/sum((v-K)**2 for v in ks)
print(f"lag-1 autocorr (sorted by x) {lag:+.3f}")
FR=[140000000,180000000,250000000,320000000,360000000,400000000]
rows=[]
for x in FR:
    P=json.load(open(X23+f'PRED_{x}.json'));Cc=P['constants']
    h=rd(X23+f'hl/hl17_{x}.txt');Dt=dth(x)
    eps=C4/h['C4p']-1
    t3=h['n3x2_hl']/Dt;t4=(h['d4cf_est']+eps*(h['d4cf_est']+h['sumS2W2']))/Dt;w1=2*h['sumS2W']/Dt;se=h['d4cf_se']/Dt
    m0=1+t3+t4
    assert abs(m0-P['m0'])<1e-12 and abs(w1-P['w1'])<1e-15 and abs(se-P['smc'])<1e-15
    e=rd(X23+f'data/e{x}.txt');l=rd(X23+f'data/l{x}_2310.txt');D=e['diag']
    V=l['sumElin2']/D;q=x*x/D
    s=math.sqrt(Cc['sig_dev2']**2+se**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
    assert abs(s-P['sigma'])<1e-12
    rows.append(dict(x=x,k=e['kappa'],V=V,q=q,m0=m0,w1=w1,se=se,s=s,sr=P['sigma_raw'],P=P,gate=e['sumR_relerr'],Dr=D/Dt-1,rK=V/q))
Kf=1.8246993251660262
a2,b2,B2=1.2085420693742845,27.694758897343146,48.303310830749524
def cab2(x):return a2+b2/math.log(x)
def verdict(K,lam=1.0,sigscale=1.0,t4shift=0.0,extra=0.0,quiet=True):
    chi3=chiab=0;sw=swc=0
    for r in rows:
        kc=r['k']-lam*(r['V']-K*r['q'])
        m0=r['m0']+t4shift
        s=math.hypot(r['s']*sigscale,extra)
        chi3+=((kc-m0-3*r['w1'])/s)**2;chiab+=((kc-m0-cab2(r['x'])*r['w1'])/s)**2
        c=(kc-m0)/r['w1'];w=(r['w1']/s)**2;sw+=w;swc+=w*c
    return chi3,chiab,swc/sw,1/math.sqrt(sw)
print("\nblind rows (own recomputation)")
for r in rows:
    kc=r['k']-(r['V']-Kf*r['q'])
    print(f"  {r['x']:>10} kappa {r['k']:.5f} dev {r['V']-Kf*r['q']:+.5f} kc {kc:.5f} c_raw {(r['k']-r['m0'])/r['w1']:.3f} c_corr {(kc-r['m0'])/r['w1']:.3f}+-{r['s']/r['w1']:.3f} z3 {(kc-r['m0']-3*r['w1'])/r['s']:+.2f} sigma {r['s']:.5f} x2/D {r['q']:.5f} W1/D {r['w1']:.5f} ratio q/w1 {r['q']/r['w1']:.4f} V D/x^2 {r['rK']:.3f} gate {r['gate']:.1e} D/Dth-1 {r['Dr']:+.1e}")
c3,cab,cw,cs=verdict(Kf)
print(f"PRIMARY: chi2 M_const {c3:.2f} M_ab2 {cab:.2f} dchi2 {cab-c3:+.2f}  weighted c {cw:.3f} +- {cs:.3f}  ({(3-cw)/cs:.1f} sigma)")
raw3=sum(((r['k']-r['m0']-3*r['w1'])/r['sr'])**2 for r in rows)
print(f"raw chi2 M_const (sigma_raw) {raw3:.2f}")
rq=sum(r['q']/r['w1'] for r in rows)/len(rows)
print(f"\nmean d c / d K = x^2/W1 = {rq:.4f}")
print("K scan: K, chi2_const, chi2_ab2, c_w +- se, sigmas from 3")
for K in [Kf-0.5,Kf-0.222,Kf-0.111,Kf,Kf+0.111,Kf+0.222,Kf+0.333,Kf+0.5,Kf+0.75,Kf+1.0]:
    c3,cab,cw,cs=verdict(K);print(f"  K {K:.3f} chi2_3 {c3:6.2f} chi2_ab2 {cab:6.2f} c {cw:.3f}+-{cs:.3f} ({(3-cw)/cs:.2f} s)")
def solveK(target,idx):
    lo,hi=Kf,Kf+5
    for _ in range(60):
        m=(lo+hi)/2;v=verdict(m)
        val=v[idx] if idx<2 else v[0]-v[1]
        if val>target:lo=m
        else:hi=m
    return m
k1=solveK(16.81,0);print(f"K needed for chi2_const <= 16.81: {k1:.3f} (dK {k1-Kf:+.3f} = {(k1-Kf)/(sd/math.sqrt(n)):.1f} naive se)")
pooled=(sum(ks)+sum(r['rK'] for r in rows))/(n+len(rows))
for lab,K in [('pooled train+blind V',pooled),('blind V only',sum(r['rK'] for r in rows)/len(rows)),('training median',srt[n//2-1]/2+srt[n//2]/2),('train x>=1e8 only',sum(t['r'] for t in tr if t['x']>=10**8)/sum(1 for t in tr if t['x']>=10**8))]:
    c3,cab,cw,cs=verdict(K);print(f"  {lab}: K {K:.3f} chi2_3 {c3:.2f} chi2_ab2 {cab:.2f} c {cw:.3f}+-{cs:.3f}")
for lam in [0.9,1.05,1.2]:
    c3,cab,cw,cs=verdict(Kf,lam=lam);print(f"  lam {lam}: chi2_3 {c3:.2f} chi2_ab2 {cab:.2f} c {cw:.3f}+-{cs:.3f}")
print("common-mode (fully correlated) systematic added via GLS:")
def gls(cov_common):
    import itertools
    nr=len(rows)
    y=[];W=[]
    for r in rows:
        kc=r['k']-(r['V']-Kf*r['q']);y.append(kc-r['m0']-3*r['w1'])
    return y
def chi_corr(sk,st4,sigscale=1.0):
    nr=len(rows);y=[];M=[[0.0]*nr for _ in range(nr)]
    for i,r in enumerate(rows):
        kc=r['k']-(r['V']-Kf*r['q']);y.append(kc-r['m0']-3*r['w1'])
    for i,ri in enumerate(rows):
        for j,rj in enumerate(rows):
            M[i][j]=sk**2*ri['q']*rj['q']+st4**2+((ri['s']*sigscale)**2 if i==j else 0)
    A=[row[:]+[y[i]] for i,row in enumerate(M)]
    for i in range(nr):
        for j in range(i+1,nr):
            f=A[j][i]/A[i][i]
            for k in range(nr+1):A[j][k]-=f*A[i][k]
    z=[0]*nr
    for i in reversed(range(nr)):z[i]=(A[i][nr]-sum(A[i][k]*z[k] for k in range(i+1,nr)))/A[i][i]
    return sum(a*b for a,b in zip(y,z))
for sk,st4,ss in [(0.111,0,1),(0.2,0,1),(0.3,0,1),(0.111,0.001,1),(0.2,0.0013,1),(0.2,0.0013,1.2),(0.3,0.002,1.2)]:
    print(f"  sigma_K {sk} common T4 {st4} sigma x{ss}: chi2_const {chi_corr(sk,st4,ss):.2f}")
print("T4 common shift needed (kappa) for chi2_const<=16.81:")
lo,hi=0,0.01
for _ in range(50):
    m=(lo+hi)/2
    if verdict(Kf,t4shift=-m)[0]>16.81:lo=m
    else:hi=m
print(f"  T4 more negative by {m:.5f} (raised kappa needs: pred lowered)")
