import diag, zpred, base4, math
rows=diag.rows; Q4=base4.Q4
SIG=1.2290890286918814; QQ=-9-4*SIG; R27=-33.2963
def Dqn(n,sumS2):
    if n in Q4: return Q4[n]/2.0**n-sumS2
    m=n-2; return -m*m+QQ*m+R27
def k4(n,sumS2,ksr):
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); nadm=N-1; base=I*I/q
    sumSE=base*sumS2*ksr/q
    return (2*I*(I-1)+base**2*Dqn(n,sumS2)-2*base*sumSE)/(nadm*base)
def d3N(n,sumS2):
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q
    return 3*base*(Dqn(n,sumS2)+sumS2)/(N*(N-1))
def dev(n):
    T=n//2-1
    z=zpred.kaplin_by_deg(rows,n); dgg=zpred.kaplin_by_deg(rows,n,diag.Cdiag)
    return sum(z[D]-dgg[D] for D in z if D<=T)
def linZ(n):
    T=n//2-1; z=zpred.kaplin_by_deg(rows,n); return sum(z[D] for D in z if D<=T)
SUMS2_28=1.121286238737982560964607085156e+09
if __name__=='__main__':
    G=base4.ing(); KB=2.0
    print("n kappa | Z=k4(2)+d3N+dev  res*n2 | B4=k4(2) res*n2 | B4+d3N res*n2")
    ss=[0,0,0]; c=0
    for n in range(17,26):
        g=G[n]; k=g['kappa']; a=k4(n,g['sumS2'],KB); d=d3N(n,g['sumS2']); v=dev(n)
        Z=a+d+v
        r=[(k-Z)*n*n,(k-a)*n*n,(k-a-d)*n*n]
        for i in range(3): ss[i]+=r[i]**2
        c+=1
        print(n,"%.5f | %.5f %6.1f | %.5f %6.1f | %.5f %6.1f"%(k,Z,r[0],a,r[1],a+d,r[2]))
    print("rms*n2", ["%.2f"%math.sqrt(s/c) for s in ss])
    print("check Dqn asymptotic vs table at 25,26,27:", [(Dqn(n,0)-(-(n-2)**2+QQ*(n-2)+R27)) for n in []])
