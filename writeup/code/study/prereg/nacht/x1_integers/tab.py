import sys
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d
for k in range(10,23):
    try: e=rd(f"train/e{k}.txt")
    except: continue
    try: h=rd(f"train/h{k}.txt")
    except: h={}
    D=e['diag']
    s=f"{k:2d} kappa={e['kappa']:.5f} t3={e['t3']:.5f}"
    if 'n3x2_hl' in h:
        s+=f" t3hl={h['n3x2_hl']/D:.5f}"
    d4=h.get('d4_exact',h.get('d4_est'))
    if d4 is not None:
        kh=1+h['n3x2_hl']/D+d4/D
        s+=f" t4hl={d4/D:.5f} kappaHL={kh:.5f} resid={e['kappa']-kh:+.5f}"
    print(s)
