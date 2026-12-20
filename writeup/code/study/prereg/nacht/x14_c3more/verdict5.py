import json,math
P=json.load(open('PREDICTIONS_x5.json'))
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    return d
names=P['models'];n=len(P['pred'])
chi=[0.0]*len(names);cs=[];scs=[];rows=[]
for p in P['pred']:
    x=p['x'];e=rd(f'data/e{x}.txt');k=e['kappa'];s=p['sigma']
    for i in range(len(names)):chi[i]+=((k-p['kappa'][i])/s)**2
    c=(k-p['m0'])/p['w1'];cs.append(c);scs.append(s/p['w1'])
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x));s4=x*(L**3-3*L**2+6*L-6);Dt=(s2*s2-s4)/2
    print(f"x={x} kappa={k:.5f} "+" ".join(f"{nm}={p['kappa'][i]:.5f}({(k-p['kappa'][i])/s:+.2f}s)" for i,nm in enumerate(names))+f" sigma={s:.5f} c_meas={c:.3f}+-{s/p['w1']:.3f} gate_sumR={e['sumR_relerr']:.1e} D/Dth-1={e['diag']/Dt-1:+.2e} tX={e['tX']:.3f}")
lim=[0,6.63,9.21,11.34,13.28,15.09][n]
print("chi2:"," ".join(f"{nm}={chi[i]:.2f}{' REJECTED' if chi[i]>lim else ''}" for i,nm in enumerate(names)),f"(reject above {lim})")
cb=sum(cs)/n;scb=math.sqrt(sum(v*v for v in scs))/n
print(f"c_bar={cb:.3f}+-{scb:.3f}; model mean c: "+" ".join(f"{nm}={sum(p['c'][i] for p in P['pred'])/n:.3f}" for i,nm in enumerate(names)))
for j in (1,2):
    a,b=chi[0],chi[j]
    if a>lim and b>lim: v='both rejected'
    elif abs(a-b)<4: v='UNDECIDED'
    else: v=(names[0] if a<b else names[j])+' WINS'
    print(f"{names[0]} vs {names[j]}: dchi2={b-a:+.2f} -> {v}")
