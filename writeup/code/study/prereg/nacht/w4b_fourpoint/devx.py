import diag, zpred, base4
rows=diag.rows; G=base4.ing()
res={}
for n in range(17,29):
    z=zpred.kaplin_by_deg(rows,n); dgg=zpred.kaplin_by_deg(rows,n,diag.Cdiag)
    dv={D:(z[D]-dgg[D])*n*n for D in z}
    T=n//2-1
    cum=lambda t: sum(dv[D] for D in dv if D<=t)
    r=None
    if n in G:
        g=G[n]; r=(g['kappa']-base4.k4(n,g['sumS2'],g['sumSE'])-base4.d3N(n))*n*n
    print(n, "r=%s"%("%.1f"%r if r is not None else "  ? "), "T*:%.1f"%cum(T), "T*+1:%.1f"%cum(T+1), "T*+2:%.1f"%cum(T+2), "all13:%.1f"%cum(13), "| per-deg:", ' '.join("%d:%.1f"%(D,dv[D]) for D in range(3,14)))
