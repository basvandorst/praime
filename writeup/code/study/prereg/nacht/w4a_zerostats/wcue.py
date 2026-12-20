import cmath, math
def wcue(N, r=math.sqrt(0.5), M=256, mmax=25):
    c={0:1+r*r,1:-r,-1:-r}
    def ip(a,b):
        s=0
        for i,x in enumerate(a):
            if x==0: continue
            for j,y in enumerate(b):
                if y==0: continue
                s+=x*y.conjugate()*c.get(j-i,0)
        return s
    basis=[]
    for k in range(N):
        v=[0j]*N; v[k]=1
        for b in basis:
            p=ip(v,b); v=[x-p*y for x,y in zip(v,b)]
        nr=math.sqrt(ip(v,v).real); v=[x/nr for x in v]; basis.append(v)
    th=[2*math.pi*i/M for i in range(M)]
    phi=[[sum(b[k]*cmath.exp(1j*k*t) for k in range(N)) for b in basis] for t in th]
    w=[1+r*r-2*r*math.cos(t) for t in th]
    K=[[math.sqrt(w[a]*w[b])*sum(phi[a][k]*phi[b][k].conjugate() for k in range(N)) for b in range(M)] for a in range(M)]
    dens=[K[a][a].real for a in range(M)]
    Es=[sum(dens[a]*cmath.exp(1j*m*th[a]) for a in range(M))/M for m in range(mmax+1)]
    E2=[]
    for m in range(1,mmax+1):
        e=[cmath.exp(1j*m*t) for t in th]
        S=sum(dens[a]*e[a] for a in range(M))/M
        cross=0
        for a in range(M):
            for b in range(M):
                cross+=abs(K[a][b])**2*(e[a]*e[b].conjugate()).real
        cross/=M*M
        E2.append(N+abs(S)**2-cross)
    return dens,Es,E2
if __name__=='__main__':
    import sys
    for N in range(2,13):
        d,Es,E2=wcue(N,M=128)
        print(N,'rho0/N %.4f'%(d[0]/N),'Es',' '.join('%.4f'%Es[m].real for m in range(1,6)),'E2',' '.join('%.4f'%x for x in E2[:N+4]))
