import sys
from an2 import analyse
def stats(fn):
    o=analyse(fn,verbose=False)
    cells=o['cells']; m=o['m']
    W=sum(v[3] for v in cells.values())
    r3=sum(v[2]*v[3] for v in cells.values())/W
    Vflat=sum(v[3]*(v[0]-3)**2 for v in cells.values())/W
    Vline=sum(v[3]*v[2]**2 for v in cells.values())/W
    top=[(j,k) for (j,k) in cells if j>=m-3 and k>=j-3]
    Wt=sum(cells[c][3] for c in top)
    Vflat_t=sum(cells[c][3]*(cells[c][0]-3)**2 for c in top)/Wt
    Vline_t=sum(cells[c][3]*cells[c][2]**2 for c in top)/Wt
    prof=o['prof']
    wq=sum(p[4] for p in prof); cqbar=sum(p[3]*p[4] for p in prof)/wq
    cq_top=[p[3] for p in prof[-6:]]
    return dict(n=o['n'],c_tot=o['c_tot'],clin=o['clin_tot'],r3=o['c_tot']-3*o['clin_tot'],r3w=r3,Vflat=Vflat,Vline=Vline,ratio=Vline/Vflat,Vflat_t=Vflat_t,Vline_t=Vline_t,ratio_t=Vline_t/Vflat_t,cqbar=cqbar,cq_minus_2clin=cqbar-2*o['clin_tot'],cq_top=cq_top,gates=(o['gateQ4'],o['gateF'],o['gateA']))
if __name__=='__main__':
    for fn in sys.argv[1:]:
        s=stats(fn)
        print("n %d c_tot %.3f clin %.3f r3 %.3f | Vflat %.3g Vline %.3g ratio %.4f | top: Vflat %.3g Vline %.3g ratio %.4f | cqbar-2clin %.3f cq_top6 %s gates %s"%(s['n'],s['c_tot'],s['clin'],s['r3'],s['Vflat'],s['Vline'],s['ratio'],s['Vflat_t'],s['Vline_t'],s['ratio_t'],s['cq_minus_2clin']," ".join("%.2f"%x for x in s['cq_top']),s['gates']))
