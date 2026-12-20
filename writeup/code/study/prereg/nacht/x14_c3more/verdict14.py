import json,math
def rd(f):
    return {l.split()[0]:float(l.split()[1]) for l in open(f) if len(l.split())==2 and l.split()[1].replace('.','',1).replace('e','',1).replace('-','').replace('+','').isdigit()}
names=['M_const','M_B','M_ab','M_c0']
new=[]
for x in (340000000,430000000,536870912):
    p=json.load(open(f'PRED_{x}.json'));e=rd(f'data/e{x}.txt')
    new.append((x,e['kappa'],p['sigma'],p['kappa'],p['m0'],p['w1'],e['sumR_relerr']))
P5=json.load(open('../x5_cdecay/PREDICTIONS_x5.json'))
old=[]
for p in P5['pred']:
    e=rd(f"../x5_cdecay/data/e{p['x']}.txt")
    old.append((p['x'],e['kappa'],p['sigma'],p['kappa'],p['m0'],p['w1'],e['sumR_relerr']))
def report(rows,lim,label):
    chi=[sum(((k-pk[i])/s)**2 for x,k,s,pk,m0,w1,g in rows) for i in range(4)]
    cs=[(k-m0)/w1 for x,k,s,pk,m0,w1,g in rows];sc=[s/w1 for x,k,s,pk,m0,w1,g in rows]
    w=[1/v**2 for v in sc];cw=sum(a*b for a,b in zip(w,cs))/sum(w);scw=1/math.sqrt(sum(w))
    print(f"{label}: n={len(rows)} chi2 "+" ".join(f"{n}={chi[i]:.2f}{' REJECTED' if chi[i]>lim else ''}" for i,n in enumerate(names))+f" (reject above {lim}); weighted c = {cw:.3f} +- {scw:.3f}")
    for j in (1,2):
        a,b=chi[0],chi[j]
        v='both rejected' if a>lim and b>lim else ('UNDECIDED' if abs(a-b)<4 else (names[0] if a<b else names[j])+' WINS')
        print(f"  {names[0]} vs {names[j]}: dchi2={b-a:+.2f} -> {v}")
for x,k,s,pk,m0,w1,g in new:
    print(f"x={x} kappa={k:.5f} "+" ".join(f"{n}={pk[i]:.5f}({(k-pk[i])/s:+.2f}s)" for i,n in enumerate(names))+f" sigma={s:.5f} c_meas={(k-m0)/w1:.3f}+-{s/w1:.3f} gate_sumR={g:.1e}")
report(new,11.34,'PRIMARY')
report(new+old,18.48,'JOINT')
