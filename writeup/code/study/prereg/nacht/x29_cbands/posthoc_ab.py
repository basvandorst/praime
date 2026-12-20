import math,json,os,sys
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
from ana29 import *
KS=json.load(open('kshare.json'));KTH=1.771
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
XF=[x for x in [130000000,150000000,170000000,190000000,220000000,240000000,280000000,460000000] if os.path.exists(f'fresh/l{x}.txt')]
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
    print(f'{lab}: pooled alpha {sum(w*r[1] for w,r in zip(wa,sel))/sum(wa):.3f} +- {1/math.sqrt(sum(wa)):.3f}  beta {sum(w*r[3] for w,r in zip(wb,sel))/sum(wb):.3f} +- {1/math.sqrt(sum(wb)):.3f}  chi2 sum {sum(r[5] for r in sel):.1f}/{6*len(sel)}')
