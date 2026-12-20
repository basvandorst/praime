import math,os
X1='/home/bas/tien-experimenten/nacht/x1_integers/'
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    return d
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
def efile(x):
    e=int(round(math.log2(x)))
    if 2**e==x:
        for p in (X1+f'train/e{e}.txt',X1+f'blind/e{e}.txt'):
            if os.path.exists(p):return p
    p=X1+f'blind2/e{x}.txt'
    return p if os.path.exists(p) else None
def old_hl(x):
    e=int(round(math.log2(x)))
    c=[]
    if 2**e==x: c=[X1+f'train/h{e}.txt',X1+f'trainc/h{e}.txt',X1+f'train/hs{e}.txt',X1+f'blind/hl{e}.txt']
    else: c=[X1+f'blind2/hl{x}.txt']
    for p in c:
        if os.path.exists(p):
            d=rd(p)
            if 'd4_est' in d or 'd4_exact' in d:return d
    return None
xs=[2**e for e in range(16,26)]+[10**7,2*10**7,3*10**7]
rows=[]
for x in xs:
    f=f'hl/hl{x}.txt'
    if not os.path.exists(f):continue
    h=rd(f); e=rd(efile(x)); D=e['diag']; Dt=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D; se=h['d4_se']/D
    m0=1+t3+t4; k=e['kappa']; c=(k-m0)/w1
    o=old_hl(x); ot4=(o.get('d4_est',o.get('d4_exact'))/D) if o else float('nan'); ot3=o['n3x2_hl']/D if o else float('nan')
    rows.append((x,k,t3,t4,se,w1,m0,c,se/w1,ot3,ot4))
    print(f"{x:>10d} log2={math.log2(x):5.2f} kappa={k:.5f} T3={t3:.5f}(old {ot3:.5f}) T4={t4:.5f}+-{se:.5f}(old {ot4:.5f} d={t4-ot4:+.5f}) W1/D={w1:.5f} M0={m0:.5f} c={c:.3f}+-{se/w1:.3f} resid_sd={h.get('resid_sd',0):.2f}")
