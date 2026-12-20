import math
SIG_DEV=0.0068; SIGC=math.sqrt((0.418**2+0.372**2+0.214**2+0.411**2)/4)
def rdc(f):
    d={};c={}
    for l in open(f):
        a=l.split()
        if a[0]=='class': c[int(a[1])]=list(map(float,a[2:]))
        elif len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d,c
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
q1=[];q2=[];q3=[];cs=[];scl=[]
for x in (10000000,20000000,30000000):
    h,ch=rdc(f"blind2/hl{x}.txt"); e,ce=rdc(f"blind2/e{x}.txt"); D=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D
    m0=1+t3+t4; z=m0+3*w1
    smc=h['d4_se']/D; spp=6.5/math.sqrt(x); s=math.sqrt(SIG_DEV**2+smc**2+spp**2+(0.75*5e-4)**2)
    k=e['kappa']; q1.append(abs(k-z)<=3*s)
    c=(k-m0)/w1; cs.append(c); scl.append(s/w1)
    cc=[];rd=[]
    for C in range(4):
        E2,Dg,S2W=ce[C]; d4,se,n3,W1,n=ch[C]
        res=E2-Dg-n3-d4; cc.append((res/W1,se/W1)); rd.append(res/Dg)
        q2.append(abs(res/W1-3)<=3*SIGC)
    q3.append(rd[3]/rd[0]>1.73)
    print(f"{x:.0e} kappa={k:.5f} Z={z:.5f} win=[{z-3*s:.5f},{z+3*s:.5f}] {'PASS' if q1[-1] else 'FAIL'} ({(k-z)/s:+.2f} sigma) M0={m0:.5f} c={c:.3f}+-{s/w1:.3f} frac={(z-m0)/(k-m0):.3f} classes "+" ".join(f"c{C}={v[0]:.3f}+-{v[1]:.3f}" for C,v in enumerate(cc))+f" ratio(res/D)3/0={rd[3]/rd[0]:.2f} gate_sumR={abs(e['sumR']/e['sumR_exact']-1):.1e} T3d-T3h={e['t3']-h['n3x2_hl']/e['diag']:+.5f}")
sm=math.sqrt(sum(v*v for v in scl))/3; cm=sum(cs)/3
print("Q1",'PASS' if all(q1) else 'FAIL',"Q2",f"{sum(q2)}/12",'PASS' if all(q2) else 'FAIL',"Q3",'PASS' if all(q3) else 'FAIL',f"Q4 mean c={cm:.3f} window [{3-3*sm:.3f},{3+3*sm:.3f}]",'PASS' if abs(cm-3)<=3*sm else 'FAIL')
