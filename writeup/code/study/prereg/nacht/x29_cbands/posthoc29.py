import math,json,os,sys
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
from ana29 import *
from bands import wshare
C=json.load(open('REGCONST_x29.json'));KS=json.load(open('kshare.json'))
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
XF=[x for x in [130000000,150000000,170000000,190000000,220000000,240000000,280000000,460000000] if os.path.exists(f'fresh/l{x}.txt')]
def vals(x,ef,lf,hf,se_scale,sig_int):
    rows,g=perbin(x,ef,lf,hf);res=[]
    for i,(a,b) in enumerate(BANDS):
        q=agg(rows,a,b);cl=C['KTH']*KS['share4'][i]*g['x2D']/q['w1']
        s=math.sqrt((se_scale*q['se'])**2+sig_int**2)/q['w1']
        res.append((q['cnl']+cl,s))
    return res
pts=[]
for x in CAL:pts.append((x,vals(x,f'cal/e{x}.txt',f'cal/l{x}.txt',f'cal/hl{x}.txt',1.25,5e-4)))
for x in XF:pts.append((x,vals(x,f'fresh/e{x}.txt',f'fresh/l{x}.txt',f'fresh/hl{x}.txt',1.25,5e-4)))
print('fresh x used',XF)
print('per-band WLS fit c_corr(b,x) = a_b + beta_b/log x over 9 cal x + fresh x (post hoc, descriptive)')
fit={}
for i in range(4):
    X=[1/math.log(x) for x,_ in pts];Y=[v[i][0] for _,v in pts];W=[1/v[i][1]**2 for _,v in pts]
    Sw=sum(W);mx=sum(w*a for w,a in zip(W,X))/Sw;my=sum(w*a for w,a in zip(W,Y))/Sw
    Sxx=sum(w*(a-mx)**2 for w,a in zip(W,X));beta=sum(w*(a-mx)*(y-my) for w,a,y in zip(W,X,Y))/Sxx;al=my-beta*mx
    chi=sum(w*(y-al-beta*a)**2 for w,a,y in zip(W,X,Y))
    sb=1/math.sqrt(Sxx);sa=math.sqrt(1/Sw+mx*mx/Sxx)
    fit[i]=(al,beta,sb,chi)
    c3=al+beta/math.log(3e8)
    print(f'  B{i+1}: a {al:6.2f} +- {sa:.2f}  beta {beta:7.2f} +- {sb:.2f}  chi2 {chi:5.1f}/{len(pts)-2}  c at 2^22 {al+beta/math.log(2**22):.2f}  at 3e8 {c3:.2f}  x->inf {al:.2f}')
om=C['omega_nominal']
print('  W1-weighted beta',round(sum(o*fit[i][1] for i,o in enumerate(om)),2),' share of the decline by band (omega_b beta_b / sum):',[round(om[i]*fit[i][1]/sum(om[j]*fit[j][1] for j in range(4)),3) for i in range(4)])
