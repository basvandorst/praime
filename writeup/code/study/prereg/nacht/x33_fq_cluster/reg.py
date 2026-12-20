import glob,collections,math
pts=collections.defaultdict(list)
for fn in glob.glob('out_*.txt')+glob.glob('val_*.txt')+glob.glob('g9_[345].txt'):
    if fn=='val_3_13.txt': continue
    d={}
    for l in open(fn):
        p=l.split()
        if not p: continue
        if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]))
        if p[0]=='gold': d.update(T3=float(p[8]))
        if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]))
        if p[0]=='kirk': d.update(ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
    if 'rK' in d: pts[d['q']].append((d['n'],d['N']*d['T3']/d['HL4'],d['rK'],d['ldiag']))
print("least squares r_K = c0 - a x over n (x = N T3/HL4), error from the scatter about the line")
print(" q  points(n)        a      se(a)   c0     rms about line   rms r_K")
def fit(L):
    m=len(L); mx=sum(x for _,x,_,_ in L)/m; mr=sum(r for _,_,r,_ in L)/m
    sxx=sum((x-mx)**2 for _,x,_,_ in L); sxr=sum((x-mx)*(r-mr) for _,x,r,_ in L)
    b=sxr/sxx; res=[r-mr-b*(x-mx) for _,x,r,_ in L]; s2=sum(e*e for e in res)/max(1,m-2)
    return -b,math.sqrt(s2/sxx),mr-b*mx,math.sqrt(s2),math.sqrt(sum(r*r for _,_,r,_ in L)/m)
for q in sorted(pts):
    L=sorted(set(pts[q]))
    if len(L)<3: 
        print("%2d  n=%s  r_K = %s"%(q,[n for n,_,_,_ in L],["%+.3f"%r for _,_,r,_ in L])); continue
    print("%2d  n=%-12s %+6.2f  %5.2f  %+5.2f   %5.2f   %5.2f"%((q,",".join(str(n) for n,_,_,_ in L))+fit(L)))
    if q==3:
        Lo=[t for t in L if t[0]%2==1]
        print("%2d  n=%-12s %+6.2f  %5.2f  %+5.2f   %5.2f   %5.2f   (odd n only)"%((q,",".join(str(n) for n,_,_,_ in Lo))+fit(Lo)))
