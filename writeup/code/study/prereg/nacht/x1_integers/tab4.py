import math
def rd(f):
    d={}
    try:
        for l in open(f):
            a=l.split()
            if len(a)==2:
                try: d[a[0]]=float(a[1])
                except: pass
    except FileNotFoundError: pass
    return d
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
rows=[]
for k in range(10,23):
    e=rd(f"train/e{k}.txt"); h=rd(f"train/h{k}.txt"); hs=rd(f"train/hs{k}.txt")
    if k>=18: h={}
    src=h if 'd4_exact' in h else hs
    d4=src.get('d4_exact', src.get('d4_est')); se=src.get('d4_se',0)
    if d4 is None: continue
    w1=h.get('w1_exact', 2*src['sumS2W'])
    n3=src['n3x2_hl']
    D=e['diag']; x=2**k; L=math.log(x)
    kh=1+n3/D+d4/D
    res=e['kappa']-kh
    rows.append((k,e['kappa'],kh,res,se/D,w1/D,D/diag_th(x)-1))
    print(f"{k} kap={e['kappa']:.5f} kHL={kh:.5f} res={res:.5f}±{se/D:.5f} W1/D={w1/D:.5f} c_eff={res/(w1/D):.3f} diag/diag_th-1={D/diag_th(x)-1:+.2e}")
print()
import statistics
sel=[r for r in rows if r[0]>=16]
for r in sel:
    k,kap,kh,res,se,w1d,_=r; L=k*math.log(2)
    print(k, f"c_eff={res/w1d:.3f}±{se/w1d:.3f} cL={res/w1d*L:.2f} resL3={res*L**3:.1f} resL2={res*L*L:.2f}")
B=statistics.mean(r[3]/r[5]*r[0]*math.log(2) for r in sel)
A3=statistics.mean(r[3]*(r[0]*math.log(2))**3 for r in sel)
c0=statistics.mean(r[3]/r[5] for r in sel)
print("B",B,"A3",A3,"c0",c0)
for name,f in [("cL",lambda r:B/(r[0]*math.log(2))*r[5]),("L3",lambda r:A3/(r[0]*math.log(2))**3),("c0",lambda r:c0*r[5]),("c3",lambda r:3*r[5])]:
    d=[r[3]-f(r) for r in sel]
    print(name, "resid", " ".join(f"{v:+.4f}" for v in d), "rms", f"{math.sqrt(sum(v*v for v in d)/len(d)):.4f}")
