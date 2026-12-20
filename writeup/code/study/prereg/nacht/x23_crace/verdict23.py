import math,json,os
exec(open('tab15.py').read())
FRESH=[x for x in [140000000,180000000,250000000,320000000,360000000,400000000] if os.path.exists(f"data/e{x}.txt") and os.path.exists(f"data/l{x}_2310.txt")]
LIM={1:6.63,2:9.21,3:11.34,4:13.28,5:15.09,6:16.81}
rows=[]
for x in FRESH:
    P=json.load(open(f'PRED_{x}.json'));C=P['constants']
    e=rd(f'data/e{x}.txt');l=rd(f"data/l{x}_{C['Q0']}.txt")
    D=e['diag'];k=e['kappa'];V=l['sumElin2']/D;f=C['lam']*(V-C['K']*x*x/D);kc=k-f
    rows.append(dict(x=x,P=P,k=k,kc=kc,f=f,V=V,gate=e['sumR_relerr'],DDt=D/diag_th(x)-1))
names=rows[0]['P']['models']
def chi(key,sig,i):return sum(((r[key]-r['P']['kappa'][i])/r['P'][sig])**2 for r in rows)
out=[]
for r in rows:
    P=r['P']
    out.append(f"x={r['x']} kappa={r['k']:.5f} f={r['f']:+.5f} kappa_c={r['kc']:.5f} c_raw={(r['k']-P['m0'])/P['w1']:.3f} c_corr={(r['kc']-P['m0'])/P['w1']:.3f}+-{P['sigma']/P['w1']:.3f} "+" ".join(f"{n}={P['kappa'][i]:.5f}({(r['kc']-P['kappa'][i])/P['sigma']:+.2f}s)" for i,n in enumerate(names))+f" sigma={P['sigma']:.5f} gate_sumR={r['gate']:.1e} D/Dth-1={r['DDt']:+.1e}")
ig=all(abs(r['gate'])<1e-12 for r in rows)
out.append(f"GATE sumR exact at all x: {'OK' if ig else 'FAIL'}")
iab2=names.index('M_ab2');ic=names.index('M_const');ix5=names.index('M_ab_x5');iB=names.index('M_B2')
rms=lambda v:math.sqrt(sum(t*t for t in v)/len(v))
rc_ab2=[r['kc']-r['P']['kappa'][iab2] for r in rows];rc_c=[r['kc']-r['P']['kappa'][ic] for r in rows]
ru_x5=[r['k']-r['P']['kappa'][ix5] for r in rows];ru_c=[r['k']-r['P']['kappa'][ic] for r in rows]
d1=min(rms(rc_ab2),rms(rc_c))<0.0040
d2=sum(t*t for t in rc_ab2)<sum(t*t for t in ru_x5)
out.append(f"DENOISE D1: rms corrected about M_ab2 {rms(rc_ab2):.5f}, about M_const {rms(rc_c):.5f} (need min < 0.00400): {'PASS' if d1 else 'FAIL'}")
out.append(f"DENOISE D2: sum sq corrected-vs-M_ab2 {sum(t*t for t in rc_ab2):.3e} < raw-vs-M_ab_x5 {sum(t*t for t in ru_x5):.3e}: {'PASS' if d2 else 'FAIL'}  (raw rms about M_ab_x5 {rms(ru_x5):.5f}, about M_const {rms(ru_c):.5f})")
out.append(f"DENOISE overall (no verdict weight in X23): {'PASS' if d1 and d2 else 'FAIL'}")
ch=[chi('kc','sigma',i) for i in range(len(names))]
lim=LIM[len(rows)]
out.append(f"PRIMARY (corrected, n={len(rows)}): chi2 "+" ".join(f"{n}={c:.2f}{' REJECTED' if c>lim else ''}" for n,c in zip(names,ch))+f" (reject above {lim})")
def race(i,j,c):
    a,b=c[i],c[j]
    if a>lim and b>lim:v='both rejected'
    elif abs(a-b)<4:v='UNDECIDED'
    else:v=(names[i] if a<b else names[j])+' WINS'
    return f"{names[i]} vs {names[j]}: dchi2={b-a:+.2f} -> {v}"
out.append("  "+race(ic,iab2,ch));out.append("  "+race(ic,iB,ch))
cs=[(r['kc']-r['P']['m0'])/r['P']['w1'] for r in rows];ws=[(r['P']['w1']/r['P']['sigma'])**2 for r in rows]
cw=sum(c*w for c,w in zip(cs,ws))/sum(ws);out.append(f"  weighted corrected c = {cw:.3f} +- {1/math.sqrt(sum(ws)):.3f}")
chr_=[chi('k','sigma_raw',i) for i in range(len(names))]
out.append("SECONDARY raw (uncorrected kappa, X14-style sigma): chi2 "+" ".join(f"{n}={c:.2f}" for n,c in zip(names,chr_)))
out.append("  "+race(ic,ix5,chr_))
print("\n".join(out))
open('verdicts23.txt','w').write("\n".join(out)+"\n")
