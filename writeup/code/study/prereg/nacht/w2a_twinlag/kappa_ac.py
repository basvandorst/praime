import math
rows=[]
for line in open('/home/bas/tien-experimenten/nacht/w2a_twinlag/zs12.txt'):
    L=line.split(); d=int(L[0]); D=int(L[1]); Phi=int(L[2]); npr=int(L[3]); r=int(L[4]); degs=[int(x) for x in L[5:5+r]]
    SQ=[float(x) for x in L[L.index('|')+1:]]
    rows.append((d,D,Phi,npr,degs,SQ))
def mob(n):
    r,k=1,2
    while k*k<=n:
        if n%k==0:
            n//=k
            if n%k==0: return 0
            r=-r
        k+=1
    return -r if n>1 else r
def irr(e): return sum(mob(k)*2**(e//k) for k in range(1,e+1) if e%k==0)//e
logprod=sum(irr(e)*math.log(1+1/((2**e-2)*(2**e-1))) for e in range(2,200))
def Omega(degs):
    w=1.0; phi=1.0; corr=0.0
    for e in degs: w/=2**e-2; phi*=2**e-1; corr+=math.log(1+1/((2**e-2)*(2**e-1)))
    return w/phi*math.exp(logprod-corr)
num={m:0.0 for m in range(1,7)}; den=0.0; share={}
for d,D,Phi,npr,degs,SQ in rows:
    dd=D-2
    if dd<2: continue
    O2=Omega(degs)**2
    den+=O2*npr*dd*(dd-1)
    share[D]=share.get(D,0)+O2*npr*dd*(dd-1)
    for m in range(1,7): num[m]+=O2*(SQ[m-1]/2**m-npr*dd)
print('predicted autocorr of kappa fluctuation, lags 1..6:',' '.join('%.4f'%(num[m]/den) for m in range(1,7)))
print('variance share by modulus degree:',' '.join('%d:%.3f'%(D,share[D]/den) for D in sorted(share)))
