import sys
from anq import load
def kirk(fn):
    d=load(fn)
    for ln in open(fn):
        p=ln.split()
        if p[0]=='kirk': d.update(gateK=float(p[2]),gateH=float(p[4]),lam_tw_ex=float(p[6]),lam_diag=float(p[8]),r_K=float(p[10]),epsbarN=float(p[12]))
    return d
if __name__=='__main__':
    res={}
    for fn in sys.argv[1:]:
        d=kirk(fn); res[(d['q'],d['n'])]=d
        print("q %2d n %2d c %.3f | 2lam_tw_ex %.3f lam_diag %.3f c_K %.3f r_K %+.3f | r(Goldbach form) %.3f | gates %.1e %.1e"%(d['q'],d['n'],d['c_tot'],2*d['lam_tw_ex'],d['lam_diag'],2*d['lam_tw_ex']+d['lam_diag'],d['r_K'],d['r'],d['gateK'],d['gateH']))
    def chk(name,cond): print(name,"PASS" if cond else "FAIL"); return cond
    a=[k for k in [(5,7),(5,8),(11,5),(13,5)] if k in res]
    chk("P5a (%d points)"%len(a), all(abs(res[k]['r_K'])<1.5 and abs(res[k]['r_K'])<abs(res[k]['r'])/3 for k in a))
    b={(3,10):(-3.3,-0.6),(3,11):(-3.7,-1.0),(3,12):(-4.1,-1.4)}
    bb=[k for k in b if k in res]
    chk("P5b (%d points)"%len(bb), all(b[k][0]<res[k]['r_K']<b[k][1] for k in bb))
    c={(11,5):(6.0,8.0),(13,5):(6.0,8.0),(5,8):(7.0,12.0),(3,12):(9.5,14.0)}
    cc=[k for k in c if k in res]
    chk("P5c (%d points)"%len(cc), all(c[k][0]<res[k]['c_tot']<c[k][1] for k in cc))
