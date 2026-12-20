import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
import hl
def pred8p(D,mmax=25):
    Phi=2**D-1; g,mult,base=hl.make(D,mmax+1)
    out={}
    for m in range(D,mmax+1):
        j=m-D
        psi0=2**m-(D if m%D==0 else 0)
        if j>=2:
            Gj=base.get(j,None)
            if Gj is None:
                Gj=sum(g[k] for k in mult if hl.deg(k)<=j)
            Gj1=base.get(j-1,0.0) if j-1>=2 else 0.0
            A1=(Phi+1)/Phi*4*hl.C*(Gj-Gj1)
        else: A1=0.0
        out[m]=-(Phi*A1+Phi-psi0-1)/((Phi-1)*2**(m/2))
    return out
if __name__=='__main__':
    for D in [int(x) for x in sys.argv[1:]]:
        p=pred8p(D)
        print('D=%d '%D+' '.join('%d:%+.5f'%(m,v) for m,v in sorted(p.items())))
