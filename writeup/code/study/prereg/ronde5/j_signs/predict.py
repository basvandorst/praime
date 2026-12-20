import sys
from analyse import load_hl, Ipoly, dbar_extrap
hl=load_hl(['hl_small.txt','hl_mid.txt','hl_cheap3.txt']+(sys.argv[2:] if __name__=='__main__' else []))
fams=open('pairs.txt').read().split()
nexact=int(sys.argv[1]) if len(sys.argv)>1 else 16
def pieces(f,n):
    N=2**n; I=Ipoly(n); base=I*I/N
    d=hl[(f,n)]
    Y=float(d['Y']); D3=float(d['D3']); nh=int(d['nh'])
    if n<=nexact and 'Dbar' in d: Db=float(d['Dbar']); sd=0.0; src='exact'
    else: Db,sd=dbar_extrap(hl,f,n,range(10,nexact+1)); src='extrap'
    sumS=float(hl[('ALL',n)]['sumS'])
    SigE=I*(I-1)-base*sumS
    mu=SigE/sumS
    b=6.0/N*(n+2-N/I)
    R4=base*base*(Y+Db)
    degHL=2.0*I**3/N**2*D3
    C1=base*base*Db+degHL
    C3=C1+b*R4-2*base*mu*Y
    return dict(N=N,I=I,base=base,Y=Y,D3=D3,nh=nh,Dbar=Db,sdD=sd,src=src,b=b,R4=R4,degHL=degHL,rho1=C1/(base*nh),rho3=C3/(base*nh),
                bterm=b*R4/(base*nh),cross=-2*base*mu*Y/(base*nh),sdrho=base*base*sd*(1+b)/(base*nh),mu=mu,SigE=SigE,sumS=sumS)
if __name__=='__main__':
    print('family n src Dbar sdD | rho_P1 n^2 | b*N | bterm n^2 | crossmodel n^2 | rho_P3 n^2 | sd_th(rho) n^2')
    for f in fams:
        for n in range(16,25):
            p=pieces(f,n)
            print('%-8s %2d %-6s %10.4f %5.2f | %9.3f | %7.4f | %8.3f | %8.3f | %8.3f | %6.3f'%(f,n,p['src'],p['Dbar'],p['sdD'],p['rho1']*n*n,p['b']*p['N'],p['bterm']*n*n,p['cross']*n*n,p['rho3']*n*n,p['sdrho']*n*n))
