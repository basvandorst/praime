import math
B=42.980417774417866; A3=232.3341871055915; C0=3.2809876482687743; SIG_DEV=0.0068
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
cs=[];scs=[];p1=[];p2=[]
for k in (23,24,25):
    h=rd(f"blind/hl{k}.txt"); e=rd(f"blind/e{k}.txt"); x=2**k; L=math.log(x); D=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D
    m0=1+t3+t4; ma=m0+3*w1; mb=m0+C0*w1; mc=m0+B/L*w1; md=m0+A3/L**3
    smc=h['d4_se']/D; spp=6.5/math.sqrt(x); s=math.sqrt(SIG_DEV**2+smc**2+spp**2+(0.75*5e-4)**2)
    kap=e['kappa']
    gate1=abs(e['sumR']/e['sumR_exact']-1)
    t3d=e['t3']; t3h=h['n3x2_hl']/e['diag']
    c=(kap-m0)/w1; cs.append(c); scs.append(s/w1)
    p1.append(abs(kap-ma)<=3*s); p2.append(kap-m0>3*s)
    near=min([("Z",abs(kap-ma)),("MB",abs(kap-mb)),("MC",abs(kap-mc)),("MD",abs(kap-md))],key=lambda t:t[1])[0]
    print(f"{k} kappa={kap:.5f} Z={ma:.5f} win=[{ma-3*s:.5f},{ma+3*s:.5f}] P1={'PASS' if p1[-1] else 'FAIL'} kappa-Z={kap-ma:+.5f} ({(kap-ma)/s:+.2f} sigma) M0={m0:.5f} kappa-M0={kap-m0:+.5f} ({(kap-m0)/s:.1f} sigma) MB={mb:.5f} MC={mc:.5f} MD={md:.5f} nearest={near} c_meas={c:.3f}+-{s/w1:.3f} frac_explained={(ma-m0)/(kap-m0):.3f} D/D_th-1={e['diag']/D-1:+.2e} gate_sumR={gate1:.1e} T3d-T3h={t3d-t3h:+.5f} (2/sqrt x={2/math.sqrt(x):.5f}) lin1={e['lin1']:.5f}")
cm=sum(cs)/3; sm=math.sqrt(sum(v*v for v in scs))/3
print("P1", "PASS" if all(p1) else "FAIL", "P2", "PASS" if all(p2) else "FAIL", f"P3 mean c={cm:.3f} window [{3-3*sm:.3f},{3+3*sm:.3f}]", "PASS" if abs(cm-3)<=3*sm else "FAIL")
