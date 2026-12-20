d={}
for l in open('val_3_13.txt'):
    p=l.split()
    if not p: continue
    if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]))
    if p[0]=='gold': d.update(T3fft=float(p[8]))
    if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]),ltw=float(p[9]))
    if p[0]=='kirk': d.update(gK=float(p[2]),gH=float(p[4]),ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
if 'rK' not in d: print("PRED_x33_2: NOT RUN (no kirk line in val_3_13.txt)"); raise SystemExit
x=d['N']*d['T3fft']/d['HL4']
g=abs(d['gK'])<1e-9 and abs(d['gH'])<1e-9
a=-3.06<=d['rK']<=-2.26; b=6.3<=d['c']<=7.5
print("(3,13): I %d  c_tot %.6f  lam_tw_ex %.6f  lam_diag %.6f  r_K %.6f  x=N T3/HL4 %.4f  r_K+x %.4f  gateK %.2e gateH %.2e"%(d['I'],d['c'],d['ltwx'],d['ldiag'],d['rK'],x,d['rK']+x,d['gK'],d['gH']))
print("gates:", "ok" if g else "FAIL")
print("P2a r_K in [-3.06, -2.26]:", "PASS" if a else "FAIL")
print("P2b c_tot in [6.3, 7.5]:", "PASS" if b else "FAIL")
print("PRED_x33_2 verdict:", "PASS" if (g and a and b) else "FAIL")
