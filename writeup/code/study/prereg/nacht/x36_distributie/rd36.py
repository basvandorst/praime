def rd(fn):
    H=None;W={}
    for l in open(fn):
        a=l.split()
        if not a: continue
        if a[0]=='H': H=dict(x=int(a[2]),W=int(a[4]),s2w=[float(v) for v in a[9:17]])
        elif a[0]=='G': W.setdefault(int(a[1]),{})['G']=dict(y=int(a[2]),psi=float(a[3]),sf2=float(a[4]),npr=int(a[6]))
        elif a[0]=='C':
            W.setdefault(int(a[1]),{}).setdefault('C',{})[int(a[3])]=dict(zip(('E2','L2','LE','Q2','D','H','N3'),[float(v) for v in a[4:11]]))
    return H,W
def tot(w,key,cells=range(8)): return sum(w['C'][c][key] for c in cells)
