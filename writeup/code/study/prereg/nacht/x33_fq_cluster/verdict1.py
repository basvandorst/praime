import glob,sys
pts=[(9,5),(17,3),(17,4),(19,3),(19,4),(23,3),(23,4),(25,3),(27,3),(49,3),(9,6),(25,4),(27,4)]
def load(fn):
    d={}
    for l in open(fn):
        p=l.split()
        if not p: continue
        if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]),Imob=float(p[9]),sA=float(p[13]),dE4=float(p[17]))
        if p[0]=='gold': d.update(gS=float(p[6]),T3fft=float(p[8]))
        if p[0]=='T3tot': d.update(T3=float(p[1]))
        if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]))
        if p[0]=='kirk': d.update(gK=float(p[2]),gH=float(p[4]),ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
        if p[0]=='rows': d.update(rKrows=float(p[2]),sdb=float(p[4]))
    return d
ok_all=True; ran=[]; notrun=[]
print(" q  n      r_K  sd_blk      x   r_K+x   c_tot  2ltw+ldiag  gates  P1a P1b P1c")
for (q,n) in pts:
    try: d=load('val_%d_%d.txt'%(q,n))
    except Exception: d={}
    if 'rK' not in d or 'sdb' not in d: notrun.append((q,n)); continue
    ran.append((q,n)); N=d['N']; x=N*d['T3']/d['HL4']
    g=(abs(d['gK'])<1e-9 and abs(d['gH'])<1e-9 and abs(d['rKrows']-d['rK'])<1e-5 and d['I']==d['Imob'] and d['sA']==0 and d['dE4']==0 and d['T3']==d['T3fft'] and abs(d['gS']-(N-1/(q-1)))<1e-3)
    a=abs(d['rK'])<=(0.5 if q>=17 else 0.8)
    b=(d['rK']+x>=1.8) if q in (9,27) else None
    c=d['sdb']<=0.35
    ok=g and a and c and (b is not False); ok_all=ok_all and ok
    print("%2d %2d  %+7.3f  %6.3f  %5.3f  %+6.3f  %6.3f  %9.3f  %5s  %s %s %s"%(q,n,d['rK'],d['sdb'],x,d['rK']+x,d['c'],2*d['ltwx']+d['ldiag'],'ok' if g else 'FAIL','P' if a else 'F','-' if b is None else ('P' if b else 'F'),'P' if c else 'F'))
print("ran",len(ran),"not run",notrun)
print("PRED_x33_1 verdict on the points that ran:","PASS" if ok_all else "FAIL")
