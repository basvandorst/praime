import diag, zpred
Q4={}
for L in open('/home/bas/tien-experimenten/ronde4/q4d_final_table.txt'):
    w=L.split()
    if w and w[0].isdigit(): Q4[int(w[0])]=float(w[3])
def ing(fn='train/ing.txt'):
    out={}
    for L in open(fn):
        w=L.split(); d={w[i]:w[i+1] for i in range(0,len(w)-1,2)}
        out[int(d['n'])]={k:float(v) for k,v in d.items()}
    return out
def k4(n,sumS2,sumSE=None,ksr=2.0):
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); nadm=N-1; base=I*I/q
    if sumSE is None: sumSE=base*sumS2*ksr/q
    return (2*I*(I-1)+base**2*(Q4[n]/q-sumS2)-2*base*sumSE)/(nadm*base)
def d3N(n):
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q
    return 3*base*(Q4[n]/q)/(N*(N-1))
if __name__=='__main__':
    G=ing(); rows=diag.rows
    print("n kappa k4pred(exact sumSE) bias bias*n2 | k4apriori(ksr=2) | d3N*n2 | dev*n2 | kappa-(k4pred+d3N) *n2 | resid-dev *n2")
    for n in sorted(G):
        if n<17: continue
        g=G[n]; kp=k4(n,g['sumS2'],g['sumSE']); ka=k4(n,g['sumS2']); T=n//2-1
        z=zpred.kaplin_by_deg(rows,n); dgg=zpred.kaplin_by_deg(rows,n,diag.Cdiag)
        dev=sum(z[D]-dgg[D] for D in z if D<=T)
        b=g['kappa']-kp; r=b-d3N(n)
        print(n,"%.5f %.5f %.5f %6.1f | %.5f | %6.1f | %6.1f | %6.1f | %6.1f"%(g['kappa'],kp,b,b*n*n,ka,d3N(n)*n*n,dev*n*n,r*n*n,(r-dev)*n*n))
