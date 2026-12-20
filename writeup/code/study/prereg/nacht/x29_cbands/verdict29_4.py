import math,json,os,sys
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
from ana29 import *
KS=json.load(open('kshare.json'));KTH=1.771
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
XF=[x for x in [130000000,170000000,460000000,240000000,150000000,190000000] if os.path.exists(f'fresh/l{x}.txt')]
OUT=[]
def g(th):return max(1-2*th,0)/(1-th)
def gb(a,b,n=400):
    s=w=0.0
    for i in range(n):
        th=(a+(b-a)*(i+0.5)/n)/32;s+=g(th)*(1-th);w+=1-th
    return s/w
G8=[gb(a,b) for a,b in FINE]
def fit(x,ef,lf,hf,sig_int=5e-4/math.sqrt(2)):
    rows,gg=perbin(x,ef,lf,hf);Y=[];S=[]
    for i,(a,b) in enumerate(FINE):
        q=agg(rows,a,b);Y.append(q['cnl']+KTH*KS['share8'][i]*gg['x2D']/q['w1']);S.append(math.sqrt((1.25*q['se'])**2+sig_int**2)/q['w1'])
    W=[1/s**2 for s in S];Sw=sum(W);mx=sum(w*v for w,v in zip(W,G8))/Sw;my=sum(w*v for w,v in zip(W,Y))/Sw
    Sxx=sum(w*(v-mx)**2 for w,v in zip(W,G8));be=sum(w*(v-mx)*(y-my) for w,v,y in zip(W,G8,Y))/Sxx;al=my-be*mx
    chi=sum(w*(y-al-be*v)**2 for w,v,y in zip(W,G8,Y))
    return al,math.sqrt(1/Sw+mx*mx/Sxx),be,1/math.sqrt(Sxx),chi,Y
print('g per fine band',[round(v,3) for v in G8])
print('post hoc: c_corr(theta) = alpha + beta (1-2theta)_+/(1-theta) on 8 bands per x')
res=[]
for x in CAL:res.append((x,)+fit(x,f'cal/e{x}.txt',f'cal/l{x}.txt',f'cal/hl{x}.txt'))
for x in XF:res.append((x,)+fit(x,f'fresh/e{x}.txt',f'fresh/l{x}.txt',f'fresh/hl{x}.txt'))
for x,al,sa,be,sb,chi,Y in res:
    print(f'{x:10d} alpha {al:5.2f} +- {sa:.2f}  beta {be:5.2f} +- {sb:.2f}  chi2 {chi:5.1f}/6  total alpha+beta/2 {al+be/2:.2f}  c8: '+' '.join(f'{v:.2f}' for v in Y))
for lab,sel in (('cal',[r for r in res if r[0]<=2**24]),('fresh',[r for r in res if r[0]>2**24])):
    if not sel:continue
    wa=[1/r[2]**2 for r in sel];wb=[1/r[4]**2 for r in sel]
    pa=sum(w*r[1] for w,r in zip(wa,sel))/sum(wa);sa=1/math.sqrt(sum(wa));pb=sum(w*r[3] for w,r in zip(wb,sel))/sum(wb);sb=1/math.sqrt(sum(wb));ch=sum(r[5] for r in sel)
    if lab=='fresh':
        p99={1:16.81,2:26.22,3:34.81,4:42.98,5:50.89,6:58.62}[len(sel)]
        R4a=abs(pa-2.0)/sa;R4b=(1.887-pb)/math.sqrt(sb**2+0.060**2);R4c=abs(pa-2.074)/math.sqrt(sa**2+0.036**2)
        OUT.append(f'test set {[r[0] for r in sel]}')
        OUT.append(f'R4a (d=0 line weight is exactly 2): alpha = {pa:.3f} +- {sa:.3f}, z = {(pa-2)/sa:+.2f} -> {"PASS" if R4a<2.58 else "FAIL"}')
        OUT.append(f'R4b (the decline is in the d=+-h lines): beta_cal - beta_test = {1.887-pb:+.3f}, z = {R4b:+.2f} -> {"PASS" if R4b>2.58 else "FAIL"} (z > 2.58)')
        OUT.append(f'R4c (alpha does not change from small x): z = {(pa-2.074)/math.sqrt(sa**2+0.036**2):+.2f} -> {"PASS" if R4c<2.58 else "FAIL"}')
        OUT.append(f'R4d (two-parameter structure fits): chi2 {ch:.1f} for {6*len(sel)} dof, limit {p99} -> {"PASS" if ch<p99 else "FAIL"}')
        OUT.append(f'pooled beta {pb:.3f} +- {sb:.3f}; implied c = alpha + beta/2 = {pa+pb/2:.3f}')
    print(f'{lab}: pooled alpha {sum(w*r[1] for w,r in zip(wa,sel))/sum(wa):.3f} +- {1/math.sqrt(sum(wa)):.3f}  beta {sum(w*r[3] for w,r in zip(wb,sel))/sum(wb):.3f} +- {1/math.sqrt(sum(wb)):.3f}  chi2 sum {sum(r[5] for r in sel):.1f}/{6*len(sel)}')

open('verdicts29_4.txt','w').write('\n'.join(OUT)+'\n');print('\n'.join(OUT))
