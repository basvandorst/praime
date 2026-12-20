import zpred, tab
rows=zpred.build()
def nprim_of(d): pass
W2A=zpred.W2A
npr={}
for fn in ['z12.txt','z13.txt']:
    for L in open(W2A+fn):
        w=L.split(); npr[int(w[0])]=int(w[3])
def Cdiag(e,n):
    D=rows[e]['D']; return npr[e]*((D-2)*2**n+1)/n**2
if __name__=='__main__':
    for n in range(17,29):
        T=n//2-1
        z=zpred.kaplin_by_deg(rows,n); dg=zpred.kaplin_by_deg(rows,n,Cdiag)
        lz=sum(z[D] for D in z if D<=T); ld=sum(dg[D] for D in dg if D<=T)
        print(n,T,"linZ %.5f linDiag %.5f dev %.5f dev*n2 %.1f"%(lz,ld,lz-ld,(lz-ld)*n*n), ' '.join("%d:%.3f"%(D,z[D]/dg[D]) for D in range(3,T+1)))
