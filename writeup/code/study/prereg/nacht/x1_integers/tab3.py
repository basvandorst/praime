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
for k in range(10,23):
    e=rd(f"train/e{k}.txt"); h=rd(f"train/h{k}.txt"); hs=rd(f"train/hs{k}.txt")
    D=e['diag']; x=2**k; L=math.log(x)
    d4=h.get('d4_exact', hs.get('d4_est')); se=0 if 'd4_exact' in h else hs.get('d4_se',0)
    w1=h.get('w1_exact', hs.get('w1_est'))
    n3=h.get('n3x2_hl', hs.get('n3x2_hl'))
    if d4 is None: continue
    kh=1+n3/D+d4/D
    res=e['kappa']-kh
    s=f"{k} kap={e['kappa']:.5f} kHL={kh:.5f} res={res:.5f}±{se/D:.5f} resL2={res*L*L:.2f}"
    if w1: s+=f" W1/D={w1/D:.5f} res/(W1/D)={res/(w1/D):.3f}"
    print(s)
