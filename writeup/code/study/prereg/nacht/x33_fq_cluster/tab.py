import glob,re,sys
rows=[]
for fn in glob.glob('out_*.txt')+glob.glob('val_*.txt'):
    d={}
    for l in open(fn):
        p=l.split()
        if not p: continue
        if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]),S0=float(p[17]))
        if p[0]=='gold': d.update(gSE=float(p[2]),gS2=float(p[4]),gdiagS=float(p[10]),T3=float(p[8]))
        if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]),ltw=float(p[9]),lG=float(p[11]),r=float(p[13]))
        if p[0]=='kirk': d.update(ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
        if p[0]=='rows': d.update(sdb=float(p[4]),sdr=float(p[8]))
        if p[0]=='ksr_tw': d.update(Ltw=float(p[5]),base2S2=float(p[11]))
    if 'rK' in d: rows.append(d)
rows.sort(key=lambda d:(d['q'],d['n']))
print(" q  n     r_K  sd_blk  sd_rms |   x=N*T3/HL4  rK+x | kappa2  ldiag   ltwx | lG'    r' | T4=(b2S2-HL4)/I^2")
for d in rows:
    N,I=d['N'],d['I']; base=I*I/N; x=N*d['T3']/d['HL4']; rho=I/N
    hole=2*N*base*(1+rho)*d['gdiagS']/d['HL4']
    print("%2d %2d %+7.3f %6.3f %6.3f | %7.3f %+7.3f | %5.2f %6.3f %6.3f | %+6.3f %+6.3f | %.3f"%(d['q'],d['n'],d['rK'],d.get('sdb',0),d.get('sdr',0),x,d['rK']+x,2*d['q']/(d['q']-1),d['ldiag'],d['ltwx'],d['lG']+hole,d['r']-hole,(d['base2S2']-d['HL4'])/I/I))
