import json,math,sys
from known import rd,rows,BZ
P=json.load(open('PRED16.json'))
names=['M_th','M_bulk','M_const','M_emp','M_ab']
new=[]
for p in P['pred']:
    x=p['x'];e=rd(f"data/e{x}.txt")
    D=e['diag'];k=e['kappa']
    dfull=e['psi_odd']-x+math.log(2*math.pi)+math.log(2)*math.floor(math.log2(x))
    new.append(dict(x=x,k=k,s=p['sigma'],pk=p['kappa'],m0=p['m0'],w1=p['w1'],g=e['sumR_relerr'],z=dfull**2/x,c=p['c']))
print(f"registered {P['registered']}")
for r in new:
    print(f"x={r['x']} kappa={r['k']:.6f} sigma={r['s']:.5f} gate sumR relerr={r['g']:.1e} "+" ".join(f"{n}={r['pk'][n]:.5f}({(r['k']-r['pk'][n])/r['s']:+.2f}s)" for n in names)+f" c_meas={(r['k']-r['m0'])/r['w1']:.3f}+-{r['s']/r['w1']:.3f} Delta^2/x={r['z']:.4f}")
chi={n:sum(((r['k']-r['pk'][n])/r['s'])**2 for r in new) for n in names}
print("PRIMARY chi2 (n=3, reject > 11.34): "+" ".join(f"{n}={chi[n]:.2f}{' REJECTED' if chi[n]>11.34 else ''}" for n in names))
for o in ('M_emp','M_const','M_bulk'):
    d=chi[o]-chi['M_th']
    v='UNDECIDED' if abs(d)<4 else ('M_th WINS' if d>0 else o+' WINS')
    print(f"  M_th vs {o}: dchi2={d:+.2f} -> {v}")
rej=chi['M_th']>11.34;lost=chi['M_th']-chi['M_emp']>=4
print("PRIMARY VERDICT M_th:", 'FAIL' if (rej or lost) else 'PASS', f"(rejected={rej}, beaten by M_emp={lost})")
cs=[(r['k']-r['m0'])/r['w1'] for r in new];sc=[r['s']/r['w1'] for r in new];w=[1/v**2 for v in sc]
cw=sum(a*b for a,b in zip(w,cs))/sum(w);print(f"weighted c new = {cw:.3f} +- {1/math.sqrt(sum(w)):.3f} (M_th 3.3125)")
cz=2*BZ;R=rows()
def cm(n,x,cb):
    return {'M_th':cb+cz,'M_bulk':cb,'M_const':3.0,'M_emp':2.748,'M_ab':1.3203388914270233+25.13633931694903/math.log(x)}[n]
jc={n:sum(((r['c']-cm(n,r['x'],r['cb']))/r['sc'])**2 for r in R)+chi[n] for n in names}
print("JOINT (23 x, no verdict weight): "+" ".join(f"{n}={jc[n]:.2f}" for n in names))
allc=[(r['c'],r['sc']) for r in R]+list(zip(cs,sc));w=[1/s**2 for c,s in allc]
print(f"weighted c all 23 = {sum(a*c for a,(c,s) in zip(w,allc))/sum(w):.3f} +- {1/math.sqrt(sum(w)):.3f}")
