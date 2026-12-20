import zpred, diag, modelZ as M, math
rows=diag.rows
V={}
for L in open('/home/bas/tien-experimenten/ronde5/k_zeros/v12_120.txt'):
    w=L.split(); d=int(w[0]); V[d]=[float(x) for x in w[3:]]
def U(d,n):
    if d==1: return 0.0
    I=zpred.Icount(n); Phi=rows[d]['Phi']
    return Phi*V[d][n-14]
def Cv(e,n):
    fs=rows[e]['fac']; s=0.0
    for sub in range(1<<len(fs)):
        dd=1; k=0
        for i,q in enumerate(fs):
            if sub>>i&1: dd=zpred.pmul(dd,q); k+=1
        s+=(-1)**(len(fs)-k)*U(dd,n)
    return s
rows12={d:r for d,r in rows.items() if r['D']<=12}
def devV(n,T):
    z=zpred.kaplin_by_deg(rows12,n,Cv); dg=zpred.kaplin_by_deg(rows12,n,diag.Cdiag)
    return sum(z[D]-dg[D] for D in z if D<=T)
SIG=1.2290890286918814; A=0.5; B=4.5+2*SIG; C=16.648252642475075
Mc=(M.SUMS2_28+A*26**2+B*26+C)/2.0**28
def sumS2(n):
    m=n-2; return Mc*2.0**n-(A*m*m+B*m+C)
if __name__=='__main__':
    import sys
    worst=0
    for d,r in rows12.items():
        for n in range(17,29):
            if n in r['C']:
                a=r['C'][n]; b=Cv(d,n); worst=max(worst,abs(a-b)/max(1.0,abs(a)))
    print("gate C from V vs W2a C tables, deg<=12, n=17..28: worst rel %.2e"%worst)
    print("sumS2 asymptotic check n=26,27:",sumS2(26)-280321221.9302313331,sumS2(27)-560642884.0465403716)
    for n in range(17,29):
        print(n,"devV*n2 %.2f  dev(deg<=13)*n2 %.2f"%(devV(n,min(n//2-1,12))*n*n,M.dev(n)*n*n))
    out=[]
    for n in range(29,61):
        s2=sumS2(n); a=M.k4(n,s2,2.0); d3=M.d3N(n,s2); dv=devV(n,12)
        out.append((n,a+d3+dv,a,d3,dv))
        print(n,"Z %.5f k4 %.5f d3N*n2 %.2f dev*n2 %+.2f tol %.4f"%(a+d3+dv,a,d3*n*n,dv*n*n,14.4/n/n))
