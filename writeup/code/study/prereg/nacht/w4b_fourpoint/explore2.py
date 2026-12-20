import modelZ as M, base4, zpred, diag, tab, math
rows=diag.rows
print("n  r2      resid(Z)*n2  resid(Zb: d3N*r2/2)*n2")
for n in range(10,29):
    fn = f'small/ing_{n}.txt' if n<16 else (f'train/ing.txt' if n<26 else f'test/ing_{n}.txt')
    if n==16: fn='small/ing_16.txt'
    g=base4.ing(fn)[n]; S2=g['sumS2']
    dfn = f'small/dec_{n}.txt' if n<=16 else (f'train/dec_{n}.txt' if n<26 else f'test/dec_{n}.txt')
    d=tab.parse(dfn); T=n//2-1
    lin=sum(d['deg'][D][1] for D in d['deg'] if D<=T)
    dg=zpred.kaplin_by_deg(rows,n,diag.Cdiag); dev=lin-sum(dg[D] for D in dg if D<=T)
    I=zpred.Icount(n); q=2.0**n
    r2=q*((I-1)/(I*(1-(n+2)/q))-1)
    a=M.k4(n,S2,2.0); d3=M.d3N(n,S2)
    print(n,"%.4f %7.1f %7.1f"%(r2,(g['kappa']-a-d3-dev)*n*n,(g['kappa']-a-d3*r2/2-dev)*n*n))
