import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import hl, wcue
cue=load('/home/bas/tien-experimenten/nacht/w4a_zerostats/cue300k.txt')
files=sys.argv[1:]
d=merge([load(f) for f in files])
Ds=[D for D in sorted(set(k[1]+2 for k in d if k[0]=="G" and k[2] in (0,1))) if D>=8]
res=[]
def rep(name,ok,txt): res.append((name,ok)); print(('PASS ' if ok else 'FAIL ')+name+': '+txt)
for D in Ds:
    N=D-2; Phi=2**D-1
    A=mergecls(d,N,[0,1])
    if A is None: continue
    n=A['w']/2
    print('==== D=%d N=%d prime chars %d'%(D,N,A['w']))
    mx=0
    for m in range(1,6):
        if m<D:
            e=-2**(-m/2)+2**(m/2)/(Phi-1); mx=max(mx,abs(A['Es'][m-1][0]-e)/abs(e))
    khl,_=hl.mean_K(D)
    for m in range(1,D+1): mx=max(mx,abs(A['E2'][m-1]-khl[m-1])/khl[m-1])
    t4=(15*Phi-81)/(4*(Phi-1)); t6=(93*Phi-729)/(8*(Phi-1))
    mx=max(mx,abs(A['tr4']-t4)/t4,abs(A['tr6']-t6)/t6)
    rep('L1 D=%d'%D, mx<=1e-6, 'max rel err %.2e (tr4 %.6f vs %.6f, tr6 %.6f vs %.6f, Es1 %.6f)'%(mx,A['tr4'],t4,A['tr6'],t6,A['Es'][0][0]))
    _,_,kw=wcue.wcue(N,M=128)
    def se(m): K=A['E2'][m-1]; return math.sqrt(max(A['E4'][m-1]-K*K,1e-30)/n)
    cells=list(range(D+1,min(2*D,25)+1))
    zs=[(A['E2'][m-1]-khl[m-1])/se(m) for m in cells]
    chi=sum(z*z for z in zs)
    ok2=chi/len(cells)<=2 and max(abs(z) for z in zs)<=4
    cells2=list(range(D-1,min(2*D,25)+1))
    chiH=sum(((A['E2'][m-1]-khl[m-1])/se(m))**2 for m in cells2)
    chiC=sum(((A['E2'][m-1]-N)/se(m))**2 for m in cells2)
    chiW=sum(((A['E2'][m-1]-kw[m-1])/se(m))**2 for m in cells2)
    ok2b=chiC>=10*chiH and chiW>=10*chiH
    rep('L2 D=%d'%D, ok2 and ok2b, 'chi2/dof %.2f (dof %d) max|z| %.2f; discrimination chi2 HL %.1f CUE %.1f WCUE %.1f; z: %s'%(chi/len(cells),len(cells),max(abs(z) for z in zs),chiH,chiC,chiW,' '.join('%d:%.4f(%+.1f)'%(m,A['E2'][m-1],z) for m,z in zip(cells,zs))))
    kc=[min(m,N) for m in range(1,26)]
    npe=A['w']*N*(N-1)/4
    ok3=True; txt=[]
    for i,f in enumerate((0.3,0.6,1.0)):
        b=round(f/N/0.005); dl=b*0.005
        fm=Fmeas(A,N,b); fh=Fpair(khl,N,dl); fc=Fpair(kc,N,dl); s=math.sqrt(fm/npe)
        good=abs(fm-fh)<=3*s+0.02*fh
        if i==0: good=good and abs(fm-fc)>5*s
        ok3=ok3 and good
        txt.append('b=%d meas %.5f+-%.5f HL %.5f CUE %.5f (%s)'%(b,fm,s,fh,fc,'ok' if good else 'X'))
    rep('L3 D=%d'%D, ok3, '; '.join(txt))
    h=A['nn']; tot=sum(h); ok4=True; txt=[]
    for nb,sv in ((5,0.2),(10,0.4),(15,0.6)):
        p=sum(h[:nb])/tot; s=math.sqrt(p/(A['w']*N/2)); pr=(N-1)/2*Fpair(khl,N,sv/N)
        good=abs(p-pr)<=3*s+0.03*pr; ok4=ok4 and good
        txt.append('s<%.1f meas %.5f+-%.5f pred %.5f (%s)'%(sv,p,s,pr,'ok' if good else 'X'))
    rep('L4 D=%d'%D, ok4, '; '.join(txt))
    W=summ(cue,N,1); Cu=summ(cue,N,0)
    hm=holestats(A,N); hw=holestats(W,N); hc=holestats(Cu,N)
    sc=math.sqrt(hm[1]**2/n+hw[1]**2/W['neff'])
    frac=(hm[0]-hc[0])/(hw[0]-hc[0])
    rep('L5 D=%d'%D, abs(hm[0]-hw[0])<=3*sc+0.008 and frac>=0.95, 'hole meas %.4f WCUE %.4f CUE %.4f SEcomb %.4f shift fraction %.3f'%(hm[0],hw[0],hc[0],sc,frac))
Rs={}
for D in Ds:
    N=D-2; Cm=mergecls(d,N,[2]); A=mergecls(d,N,[0,1])
    if Cm is None or A is None: continue
    b=round(0.3/N/0.005); Rs[N]=Fmeas(Cm,N,b)/Fmeas(A,N,b)
    print('composite chars N=%d: %d, R=%.4f'%(N,Cm['w'],Rs[N]))
if 9 in Rs and 10 in Rs:
    rep('L6', 0.70<=Rs[9]<=0.92 and 0.72<=Rs[10]<=0.95 and Rs[10]>=Rs[9]-0.02, 'R(9) %.4f R(10) %.4f'%(Rs[9],Rs[10]))
print('SUMMARY',' '.join(('%s:%s'%(a,'P' if b else 'F')) for a,b in res))
