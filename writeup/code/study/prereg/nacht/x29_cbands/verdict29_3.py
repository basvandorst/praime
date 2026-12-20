import math,json,os,sys
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
os.chdir('/home/bas/tien-experimenten/nacht/x29_cbands')
exec(open('tab15.py').read())
from ana29 import rdall
from bands import BANDS,FINE
C=json.load(open('REGCONST_x29.json'));C['shapes'].update(json.load(open('shapes3.json')));C['families'].update({'T3ZONE':['OVL','STEP'],'LOGTH':['LOGTH']});KS8=json.load(open('kshare.json'))['share8']
XF=[130000000,170000000,460000000,240000000,150000000,190000000]
OUT=[]
def p(s=''):OUT.append(s)
done=[x for x in XF if os.path.exists(f'fresh/l{x}.txt') and os.path.exists(f'fresh/PRED_{x}.json')]
p(f'X29 verdicts (REG_x29_3 test set). completed fresh x (registered order): {done}')
gate=True;per=[]
for x in done:
    P=json.load(open(f'fresh/PRED_{x}.json'));e=rdall(f'fresh/e{x}.txt');l=rdall(f'fresh/l{x}.txt')
    D=e['diag'];x2D=x*x/D
    if abs(e['sumR_relerr'])>=1e-12:gate=False
    rows=[]
    for i,(a,b) in enumerate(BANDS):
        q=P['bands4'][i]
        E2=sum(e['ebin'][j][0] for j in range(a,b))/D;V=sum(l['lbin'][j] for j in range(a,b))/D
        craw=(E2-q['m0'])/q['w1'];cnl=craw-V/q['w1'];clin=C['KTH']*C['share4'][i]*x2D/q['w1']
        rows.append(dict(craw=craw,cnl=cnl,clin=clin,ccorr=cnl+clin,sig=q['sig_c'],w1=q['w1'],x2D=x2D))
    r8=[]
    for i,(a,b) in enumerate(FINE):
        q=P['bands8'][i]
        E2=sum(e['ebin'][j][0] for j in range(a,b))/D;V=sum(l['lbin'][j] for j in range(a,b))/D
        craw=(E2-q['m0'])/q['w1'];cnl=craw-V/q['w1'];clin=C['KTH']*KS8[i]*x2D/q['w1']
        r8.append(dict(craw=craw,cnl=cnl,ccorr=cnl+clin,se=q['se_t4']/q['w1']))
    T=P['total'];E2=e['kappa'];V=l['sumElin2']/D
    tot=dict(craw=(E2-T['m0'])/T['w1']);tot['cnl']=tot['craw']-V/T['w1'];tot['ccorr']=tot['cnl']+C['KTH']*x2D/T['w1']
    per.append((x,rows,r8,tot,P))
    p(f'x={x} gate sumR_relerr {e["sumR_relerr"]:.1e}; total c_raw {tot["craw"]:.3f} c_nl {tot["cnl"]:.3f} c_corr(K_th) {tot["ccorr"]:.3f} (M_ab2 at K_th {P["c_Mab2_Kth"]:.3f})')
    p('   band  c_raw   c_nl   c_lin  c_corr  sigma_c')
    for i,r in enumerate(rows):p(f'   B{i+1}  {r["craw"]:6.3f} {r["cnl"]:6.3f} {r["clin"]:6.3f} {r["ccorr"]:6.3f} {r["sig"]:6.3f}')
    p('   8 bands c_corr: '+' '.join(f'{r["ccorr"]:.2f}' for r in r8)+' | c_nl: '+' '.join(f'{r["cnl"]:.2f}' for r in r8)+' | T4 se_c: '+' '.join(f'{r["se"]:.2f}' for r in r8))
p(f'GATE (sumR relerr < 1e-12 at every x): {"PASS" if gate else "FAIL"}')
if not per:
    open('verdicts29_3.txt','w').write('\n'.join(OUT)+'\n');sys.exit()
def pool(key):
    res=[]
    for i in range(4):
        w=[1/r[1][i]['sig']**2 for r in per];v=[r[1][i][key] for r in per]
        res.append((sum(a*b for a,b in zip(w,v))/sum(w),1/math.sqrt(sum(w))))
    return res
def flat_chi2(vals,extra):
    w=[1/(s*s+e*e) for (v,s),e in zip(vals,extra)]
    m=sum(a*v for a,(v,s) in zip(w,vals))/sum(w)
    return sum(a*(v-m)**2 for a,(v,s) in zip(w,vals)),m
cc=pool('ccorr');cn=pool('cnl');cr=pool('craw')
x2D_w1=[per[0][1][i]['x2D']/per[0][1][i]['w1'] for i in range(4)]
ksys=[C['KTH']*C['share_sigma']*f for f in x2D_w1]
p('');p('Pooled over x (inverse variance): band c_raw / c_nl / c_corr +- sigma')
for i in range(4):p(f'   B{i+1} {cr[i][0]:.3f} / {cn[i][0]:.3f} / {cc[i][0]:.3f} +- {cc[i][1]:.3f}  (K-share sys {ksys[i]:.3f})')
lim=C['chi2_99_3dof']
c1,m1=flat_chi2(cc,ksys)
p('');p(f'R1 (M1 F2-flat, c_corr equal in every band): chi2 = {c1:.2f} (3 dof, limit {lim}), weighted mean {m1:.3f} -> {"FAIL (M1 rejected)" if c1>lim else "PASS (flat not rejected)"}')
c1b,m1b=flat_chi2(cn,[0,0,0,0])
p(f'R1b (M1 on the non-linear part, c_nl flat): chi2 = {c1b:.2f}, mean {m1b:.3f} -> {"FAIL" if c1b>lim else "PASS"}')
D=[(cc[i][0]-C['cref'][i],math.sqrt(cc[i][1]**2+C['cref_sem'][i]**2)) for i in range(4)]
p('');p('R2 drop from the small-x reference (x 2^20..2^24): Delta_b = c_corr(b, fresh) - c_ref(b)')
for i in range(4):p(f'   B{i+1} c_ref {C["cref"][i]:.3f}  Delta {D[i][0]:+.3f} +- {D[i][1]:.3f}')
om=C['omega_nominal']
p(f'   W1-weighted mean Delta {sum(o*d for o,(d,s) in zip(om,D)):+.3f}')
z4=D[3][0]/D[3][1]
p(f'R3a (B4 does not decline): Delta_4 = {D[3][0]:+.3f} +- {D[3][1]:.3f}, z = {z4:+.2f} -> {"PASS" if abs(z4)<2.58 else "FAIL"} (|z| < 2.58)')
fits={}
for k,sh in C['shapes'].items():
    w=[1/s**2 for d,s in D]
    A=sum(a*g*d for a,g,(d,s) in zip(w,sh,D))/sum(a*g*g for a,g in zip(w,sh))
    chi=sum(a*(d-A*g)**2 for a,g,(d,s) in zip(w,sh,D))
    fits[k]=(chi,A)
    p(f'   shape {k:7s} amplitude {A:+.3f}  chi2 {chi:6.2f}  {"REJECTED" if chi>lim else "not rejected"}')
fam={f:min(fits[m][0] for m in ms) for f,ms in C['families'].items()}
best=min(fam,key=fam.get);others=sorted((v-fam[best],f) for f,v in fam.items() if f!=best)
p('   family chi2: '+', '.join(f'{f} {v:.2f}' for f,v in fam.items()))
if fam[best]>lim:p('   R2 VERDICT: every family rejected (no registered shape fits)')
elif others[0][0]>=C['dchi2_win']:p(f'   R2 VERDICT: {best} SUPPORTED (beats every other family by >= {C["dchi2_win"]}; next {others[0][1]} at +{others[0][0]:.2f})')
else:p(f'   R2 VERDICT: UNDECIDED between {best} and '+', '.join(f for d,f in others if d<C['dchi2_win']))
for f,ms in C['families'].items():
    if fam[f]-fam[best]>=C['dchi2_win']:p(f'   excluded relative to {best}: {f} (dchi2 {fam[f]-fam[best]:.2f})')
p('');p('Secondary (no verdict weight): 8-band pooled c_corr, c_nl (equal weights over x)')
for i in range(8):
    p(f'   bin {4*i}-{4*i+3}: c_corr {sum(r[2][i]["ccorr"] for r in per)/len(per):.3f}  c_nl {sum(r[2][i]["cnl"] for r in per)/len(per):.3f}')
p(f'   total c_corr per x: '+', '.join(f'{r[0]:.2e}: {r[3]["ccorr"]:.3f}' for r in per))
open('verdicts29_3.txt','w').write('\n'.join(OUT)+'\n')
print('\n'.join(OUT))
