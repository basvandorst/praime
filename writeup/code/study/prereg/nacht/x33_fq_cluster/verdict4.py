pts=[(11,6),(17,5),(19,5)]
ran=[]; ok=True; phis=[]
for q,n in pts:
    d={}
    try:
        for l in open('val_%d_%d.txt'%(q,n)):
            p=l.split()
            if not p: continue
            if p[0]=='q': d.update(N=int(p[5]),I=int(p[7]),sA=float(p[13]))
            if p[0]=='gold': d.update(T3fft=float(p[8]))
            if p[0]=='T3tot': d.update(T3=float(p[1]))
            if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]))
            if p[0]=='kirk': d.update(gK=float(p[2]),gH=float(p[4]),ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
    except Exception: pass
    if 'rK' not in d: print("(%d,%d): not run"%(q,n)); continue
    u=d['N']*d['I']**2/d['HL4']; phi=d['rK']/u
    g=abs(d['gK'])<1e-9 and abs(d['gH'])<1e-9 and d['T3']==d['T3fft'] and d['sA']==0
    b=abs(d['rK'])<=1.0
    ran.append((q,n)); phis.append(phi); ok=ok and g and b
    print("(%d,%d): I %d c_tot %.4f lam_tw_ex %.4f lam_diag %.4f r_K %+.4f u %.2f phi %+.5f gates %s P4b %s"%(q,n,d['I'],d['c'],d['ltwx'],d['ldiag'],d['rK'],u,phi,'ok' if g else 'FAIL','P' if b else 'F'))
if len(ran)<2: print("PRED_x33_4: NOT RUN (fewer than two points)"); raise SystemExit
m=sum(phis)/len(phis); a=-0.010<=m<=0.010
print("mean phi over %d points: %+.5f  P4a [-0.010, +0.010]: %s"%(len(ran),m,'PASS' if a else 'FAIL'))
print("PRED_x33_4 verdict:", "PASS" if (ok and a) else "FAIL")
