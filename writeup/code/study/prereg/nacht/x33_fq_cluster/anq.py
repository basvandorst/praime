import sys,re
def load(fn):
    d={}
    for ln in open(fn):
        p=ln.split()
        if p[0]=='q':
            d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]))
        elif p[0]=='gold':
            d.update(gSE=float(p[2]),gS2=float(p[4]),gS=float(p[6]),T3=float(p[8]),gdiagS=float(p[10]))
        elif p[0]=='ksr_tw':
            d.update(ksr_tw=float(p[1]),ksr_G=float(p[3]),Ltw=float(p[5]),LG=float(p[7]),nd=float(p[9]),base2S2=float(p[11]))
        elif p[0]=='HL4sumS4':
            d.update(sumS4=float(p[1]),HL4=float(p[3]),bias=float(p[5]),c_tot=float(p[7]),lam_tw=float(p[9]),lam_G=float(p[11]),r=float(p[13]))
        elif p[0]=='class':
            d.setdefault('cls',{})[int(p[1])]={p[i]:float(p[i+1]) for i in range(2,len(p),2)}
        elif p[0]=='prof':
            d.setdefault('prof',{})[int(p[1])]={p[i]:float(p[i+1]) for i in range(2,len(p),2)}
    return d
if __name__=='__main__':
    for fn in sys.argv[1:]:
        d=load(fn); N=d['N']; I=d['I']; base=I*I/N
        if 'HL4' in d:
            u=d['HL4']/N
            diag=2*base*d['gdiagS']/u
            sumE=sum(c['tA']-base*c['tS'] for c in d['cls'].values())
            print("q %d n %2d I %d c %.3f lam_tw %.3f lam_G %.3f r %.3f | Gdiag(lam units) %.3f r/Gdiag %.3f | 2base*sumE/u %.3f  I/N %.4f base^2/u %.4f"%(d['q'],d['n'],I,d['c_tot'],d['lam_tw'],d['lam_G'],d['r'],diag,d['r']/diag,2*base*sumE/u,I/N,base*base/u))
        else:
            print("q %d n %2d I %d ksr_tw %.4f ksr_G %.4f"%(d['q'],d['n'],I,d['ksr_tw'],d['ksr_G']))
