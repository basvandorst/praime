import math
exec(open('ana.py').read().replace('print(f"','0 and print(f"'))
tr=list(rows)
def wls(basis,sd,pp=6.5,sel=lambda x:True):
    d=[r for r in tr if sel(r[0])]
    n=len(basis(d[0][0],d[0][5]))
    M=[[0]*n for _ in range(n)];b=[0]*n
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in d:
        s2=sd**2+se**2+(pp/math.sqrt(x))**2; y=k-m0; f=basis(x,w1)
        for i in range(n):
            b[i]+=f[i]*y/s2
            for j in range(n):M[i][j]+=f[i]*f[j]/s2
    if n==1: p=[b[0]/M[0][0]]
    else:
        det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
        p=[(M[1][1]*b[0]-M[0][1]*b[1])/det,(-M[1][0]*b[0]+M[0][0]*b[1])/det]
    chi=0;res=[]
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in d:
        r=k-m0-sum(pi*g for pi,g in zip(p,basis(x,w1))); res.append(r); chi+=r*r/(sd**2+se**2+(pp/math.sqrt(x))**2)
    return p,chi,math.sqrt(sum(r*r for r in res)/len(res)),len(d)
models={'c=3':None,'const':lambda x,w:[w],'B/logx':lambda x,w:[w/math.log(x)],'a+b/logx':lambda x,w:[w,w/math.log(x)],'c+pp/sqrtx':lambda x,w:[w,1/math.sqrt(x)],'B/logx+pp':lambda x,w:[w/math.log(x),1/math.sqrt(x)]}
for sd in (0.003,0.0045):
  for pp in (0,6.5):
    for nm,bs in models.items():
        if bs is None:
            chi=sum((k-m0-3*w1)**2/(sd**2+se**2+(pp/math.sqrt(x))**2) for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr)
            rms=math.sqrt(sum((k-m0-3*w1)**2 for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr)/len(tr))
            print(f"sd={sd} pp={pp} {nm:12s} chi2={chi:6.2f}/{len(tr)} rms={rms:.5f}");continue
        p,chi,rms,n=wls(bs,sd,pp)
        print(f"sd={sd} pp={pp} {nm:12s} p={['%.4f'%v for v in p]} chi2={chi:6.2f}/{n-len(p)} rms={rms:.5f}")
print("x>=2^20 only")
for nm,bs in models.items():
    if bs is None: continue
    p,chi,rms,n=wls(bs,0.0045,6.5,lambda x:x>=2**20)
    print(f"{nm:12s} p={['%.4f'%v for v in p]} chi2={chi:6.2f}/{n-len(p)} rms={rms:.5f}")
