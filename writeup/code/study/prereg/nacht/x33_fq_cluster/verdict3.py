d={}
for l in open('val_5_9.txt'):
    p=l.split()
    if not p: continue
    if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]),sA=float(p[13]))
    if p[0]=='gold': d.update(T3fft=float(p[8]))
    if p[0]=='T3tot': d.update(T3=float(p[1]))
    if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]))
    if p[0]=='kirk': d.update(gK=float(p[2]),gH=float(p[4]),ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
if 'rK' not in d: print("PRED_x33_3: NOT RUN (no kirk line in val_5_9.txt)"); raise SystemExit
N,I=d['N'],d['I']; x=N*d['T3fft']/d['HL4']; u=N*I*I/d['HL4']
g=abs(d['gK'])<1e-9 and abs(d['gH'])<1e-9 and d['T3']==d['T3fft'] and d['sA']==0
a=-1.0<=d['rK']<=0.2
print("(5,9): I %d  c_tot %.6f  lam_tw_ex %.6f  lam_diag %.6f  r_K %.6f  x %.4f  N I^2/HL4 %.2f  r_K/(N I^2/HL4) %+.5f  gateK %.2e gateH %.2e"%(I,d['c'],d['ltwx'],d['ldiag'],d['rK'],x,u,d['rK']/u,d['gK'],d['gH']))
print("gates:", "ok" if g else "FAIL")
print("P3 r_K in [-1.0, +0.2]:", "PASS" if a else "FAIL")
print("PRED_x33_3 verdict:", "PASS" if (g and a) else "FAIL")
