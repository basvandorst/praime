import math,sys
from lib import *
PR={'t':2,'t+1':3,'t2+t+1':7,'t3+t+1':11,'t3+t2+1':13,'t(t+1)':6}
FACT={2:[2],3:[3],7:[7],11:[11],13:[13],6:[2,3]}
def vP(h,P):
    if h==0: return 99
    v=0
    while pmod(h,P)==0:
        q=0;a=h;db=P.bit_length()
        while a and a.bit_length()>=db:
            s=a.bit_length()-db; q|=1<<s; a^=P<<s
        h=q;v+=1
        if v>=2: break
    return v
def rho_local(P,v):
    q=2**deg(P)
    if v==0: return (1-2/q)/((1-2/q**2)*math.sqrt(q))
    if v==1: return (1-1/q)/math.sqrt((1-2/q**2)*(1-1/q**2)*q)
    return 1/((1+1/q)*math.sqrt(q))
def rho_pred(Q,h):
    r=1.0
    for P in FACT[Q]: r*=rho_local(P,min(vP(h,P),2))
    return r
def vstats(C,S,M):
    num=sum(C[h]*C[h] for h in range(1,M)); den=sum(2*S[h] for h in range(1,M))
    z=[C[h]/math.sqrt(2*S[h]) for h in range(1,M) if S[h]]
    m2=sum(x*x for x in z)/len(z); m4=sum(x**4 for x in z)/len(z)
    return num/den, m4/m2**2
def class_ratio(C,S,M,P):
    g={0:[0,0],1:[0,0],2:[0,0]}
    for h in range(1,M):
        v=min(vP(h,P),2); g[v][0]+=C[h]*C[h]; g[v][1]+=2*S[h]
    return {k:v[0]/v[1] for k,v in g.items()}
def cross(Ca,Sa,Cb,Sb,M,Q):
    out={}
    for key in ([0,1,2] if len(FACT[Q])==1 else ['all']):
        sxy=sx=sy=0.0; pred=0.0; k=0
        for h in range(1,M):
            if key!='all' and min(vP(h,Q),2)!=key: continue
            g=clmul(h,Q)
            if Sa[h]==0 or Sb[g]==0: continue
            x=Ca[h]/math.sqrt(2*Sa[h]); y=Cb[g]/math.sqrt(2*Sb[g])
            sxy+=x*y; sx+=x*x; sy+=y*y; pred+=rho_pred(Q,h); k+=1
        out[key]=(sxy/math.sqrt(sx*sy), pred/k, k)
    return out
if __name__=='__main__':
    d=sys.argv[1]; ns=list(map(int,sys.argv[2].split(',')))
    data={n:(load('C',n,d),load('S',n,d),load('L',n,d)) for n in ns}
    for n in ns:
        C,S,L=data[n]; M=1<<n
        r,k=vstats(C,S,M)
        lv=sum(L[h]*L[h] for h in range(1,M))/((M-1)*2**(n+1))
        cr={nm:class_ratio(C,S,M,P) for nm,P in [('t',2),('t+1',3),('t2+t+1',7)]}
        print(f'n={n} V1 ratio={r:.5f} dev={r-1:+.5f} tol={2**(-n/4):.4f} | V2 kurt={k:.4f} tol={2**(-(n-8)/4):.4f} | LV ratio={lv:.5f}')
        print('   V3',{a:{b:round(c,4) for b,c in v.items()} for a,v in cr.items()})
    for n in ns:
        for nm,Q in PR.items():
            m=n+deg(Q)
            if m not in data: continue
            Ca,Sa,La=data[n]; Cb,Sb,Lb=data[m]; M=1<<n
            res=cross(Ca,Sa,Cb,Sb,M,Q)
            xs=[La[h] for h in range(1,M)]; ys=[Lb[clmul(h,Q)] for h in range(1,M)]
            rl=sum(a*b for a,b in zip(xs,ys))/math.sqrt(sum(a*a for a in xs)*sum(b*b for b in ys))
            print(f'X n={n}->{m} Q={nm}',{k:(round(v[0],4),round(v[1],4),v[2]) for k,v in res.items()},f'| liouville {rl:.4f} pred {2**(-deg(Q)/2):.4f}')
