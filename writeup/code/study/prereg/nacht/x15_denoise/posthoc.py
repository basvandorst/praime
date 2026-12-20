import math,json,os
exec(open('tab15.py').read())
K=1.8246993251660262
pts=[]
for x in TRAIN:
    if x<2**20: continue
    r=row(x,(2310,));pts.append((x,r['kappa']-(r['V2310']-K*x*x/r['D']),r['m0'],r['w1'],r['se'],'train'))
for x in [120000000,160000000,200000000,230000000]:
    if not os.path.exists(f'data/l{x}_2310.txt'):continue
    P=json.load(open(f'PRED_{x}.json'));e=rd(f'data/e{x}.txt');l=rd(f'data/l{x}_2310.txt');D=e['diag']
    kc=e['kappa']-(l['sumElin2']/D-K*x*x/D)
    pts.append((x,kc,P['m0'],P['w1'],P['smc'],'fresh'))
sd=0.001776
def wfit(basis):
    n=len(basis(1e8));M=[[0]*n for _ in range(n)];v=[0]*n;chi=0
    for x,kc,m0,w1,se,_ in pts:
        s2=sd**2+se**2+(6.5/math.sqrt(x))**2;f=[g*w1 for g in basis(x)];y=kc-m0
        for i in range(n):
            v[i]+=f[i]*y/s2
            for j in range(n):M[i][j]+=f[i]*f[j]/s2
    if n==1:
        s=[v[0]/M[0][0]];cov=[[1/M[0][0]]]
    else:
        det=M[0][0]*M[1][1]-M[0][1]*M[1][0];s=[(M[1][1]*v[0]-M[0][1]*v[1])/det,(-M[1][0]*v[0]+M[0][0]*v[1])/det];cov=[[M[1][1]/det,-M[0][1]/det],[-M[1][0]/det,M[0][0]/det]]
    chi=sum((kc-m0-sum(g*w1*c for g,c in zip(basis(x),s)))**2/(sd**2+se**2+(6.5/math.sqrt(x))**2) for x,kc,m0,w1,se,_ in pts)
    return s,cov,chi
for x,kc,m0,w1,se,t in pts:print(f"{x:>10} {t:5s} c_corr={(kc-m0)/w1:.3f} +- {math.sqrt(sd**2+se**2)/w1:.3f}")
s,cov,chi=wfit(lambda x:[1.0,1/math.log(x)]);print(f"joint a+b/L: a={s[0]:.3f}+-{math.sqrt(cov[0][0]):.3f} b={s[1]:.2f}+-{math.sqrt(cov[1][1]):.2f} chi2={chi:.2f} n={len(pts)}")
s,cov,chi=wfit(lambda x:[1.0]);print(f"joint const: c0={s[0]:.3f}+-{math.sqrt(cov[0][0]):.3f} chi2={chi:.2f}")
s,cov,chi=wfit(lambda x:[1/math.log(x)]);print(f"joint B/L: B={s[0]:.2f} chi2={chi:.2f}")
chi3=sum((kc-m0-3*w1)**2/(sd**2+se**2+(6.5/math.sqrt(x))**2) for x,kc,m0,w1,se,_ in pts);print(f"joint c=3: chi2={chi3:.2f}")
