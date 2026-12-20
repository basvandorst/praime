import sys, math
WT={}
for l in open('win_tables.txt'):
    a=l.split(); WT[(int(a[1]),int(a[2]),int(a[3]))]=float(a[4])
def load(f):
    D={}
    for l in open(f):
        a=l.split()
        if a[0]=='n': n=int(a[1]); cnt=int(a[3])
        if a[0]=='W': D[(int(a[1]),int(a[2]),int(a[3]))]=(float(a[4]),float(a[5]),float(a[6]))
    return n,cnt,D
def rows(f, rmax=12):
    n,cnt,D=load(f); rho=cnt/2**n; out=[]
    for (k,s,r),(c,s1,s2) in sorted(D.items()):
        if (k,s,r) not in WT or r>rmax: continue
        H=2**k; mu=H*rho
        v=s2/c-2*mu*s1/c+mu*mu
        p=H*rho*(1-rho)+H*rho*rho*WT[(k,s,r)]
        pa=H*rho*(1-rho)-H*rho*rho*(k+1)
        se=math.sqrt((2+1/mu)/c)
        out.append((n,k,s,r,int(c),v/p,se,v/pa,p/pa))
    return out
if __name__=='__main__':
    for f in sys.argv[1:]:
        for x in rows(f):
            if x[3]<=6 and x[2]==2**x[1]//2: print('n%d k%d s%d r%d nw%d obs/pred %.4f se %.4f | obs/aligned %.4f pred/aligned %.4f'%x)
