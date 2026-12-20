import math
exec(open('ana.py').read().replace('print(f"','0 and print(f"'))
tr=[r for r in rows]
def wls(basis,sd):
    import itertools
    n=len(basis(tr[0][0]))
    M=[[0]*n for _ in range(n)];b=[0]*n
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr:
        s2=sd**2+se**2; y=k-m0; f=[g*w1 for g in basis(x)]
        for i in range(n):
            b[i]+=f[i]*y/s2
            for j in range(n):M[i][j]+=f[i]*f[j]/s2
    if n==1: p=[b[0]/M[0][0]]; cov=[[1/M[0][0]]]
    else:
        det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
        inv=[[M[1][1]/det,-M[0][1]/det],[-M[1][0]/det,M[0][0]/det]]
        p=[inv[0][0]*b[0]+inv[0][1]*b[1],inv[1][0]*b[0]+inv[1][1]*b[1]]; cov=inv
    chi=0;res=[]
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr:
        pred=m0+sum(pi*g for pi,g in zip(p,basis(x)))*w1
        r=k-pred; res.append(r); chi+=r*r/(sd**2+se**2)
    return p,cov,chi,res
models={'const':lambda x:[1.0],'B/logx':lambda x:[1/math.log(x)],'a+b/logx':lambda x:[1.0,1/math.log(x)],'A/log^2x(c)':lambda x:[1/math.log(x)**2]}
for sd in (0.0,0.003,0.005,0.0068):
    for nm,bs in models.items():
        p,cov,chi,res=wls(bs,sd)
        rms=math.sqrt(sum(r*r for r in res)/len(res))
        print(f"sd={sd} {nm:12s} p={['%.4f'%v for v in p]} se={['%.4f'%math.sqrt(cov[i][i]) for i in range(len(p))]} chi2={chi:.2f}/{len(tr)-len(p)} rms={rms:.5f}")
    p,cov,chi,res=wls(lambda x:[1.0],sd)
    chi3=sum((k-m0-3*w1)**2/(sd**2+se**2) for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr) if sd>0 else 0
    print(f"sd={sd} c=3 fixed chi2={chi3:.2f}/{len(tr)}")
