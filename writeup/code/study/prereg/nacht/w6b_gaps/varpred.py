import sys
T={};R={}
for l in open('hl_tables.txt'):
    a=l.split()
    if a[0]=='T': T[int(a[1])]=float(a[2])
    else: R[int(a[1])]=float(a[2])
def Tk(k): return T[k] if k<=16 else 2**k-k-2
def V_al(n,cnt,k):
    rho=cnt/2**n; H=2**k
    return H*rho*(1-rho)+H*rho*rho*(Tk(k)-(H-1))
CS={}
def V_sl(n,cnt,H):
    rho=cnt/2**n
    if H not in CS: CS[H]=sum((H-d)*(R[d]-1) for d in range(1,H))
    return H*rho*(1-rho)+2*rho*rho*CS[H]
def load(f):
    D={'al':{},'sl':{}}
    for l in open(f):
        a=l.split()
        if a[0]=='n': D['n']=int(a[1]); D['cnt']=int(a[3])
        if a[0]=='aligned': D['al'][int(a[1])]=(int(a[2]),float(a[4]),float(a[6]))
        if a[0]=='sliding': D['sl'][int(a[1])]=(int(a[3]),float(a[5]),float(a[7]),float(a[9]),float(a[11]))
    return D
if __name__=='__main__':
    for f in sys.argv[1:]:
        D=load(f); n=D['n']; c=D['cnt']; rho=c/2**n
        out=[]
        for k,(nb,m,v) in sorted(D['al'].items()):
            if k<3: continue
            p=V_al(n,c,k); se=(2/nb)**.5
            out.append('k%d %.4f(%.1f)'%(k,v/p,(v/p-1)/se))
        print('n',n,'AL',' '.join(out))
        out=[]
        for H,(nw,m,v,m3,m4) in sorted(D['sl'].items()):
            p=V_sl(n,c,H); se=(2*H/2**n)**.5
            pois=H*rho
            out.append('H%d %.4f(%.1f) pois%.3f'%(H,v/p,(v/p-1)/se,v/pois))
        print('n',n,'SL',' '.join(out))
