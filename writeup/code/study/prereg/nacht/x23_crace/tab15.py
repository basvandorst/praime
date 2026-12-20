import math,os
N='/home/bas/tien-experimenten/nacht/'
X1=N+'x1_integers/'
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    return d
def efile(x):
    e=int(round(math.log2(x)))
    c=[]
    if 2**e==x: c+=[X1+f'train/e{e}.txt',X1+f'blind/e{e}.txt']
    c+=[X1+f'blind2/e{x}.txt',N+f'x5_cdecay/data/e{x}.txt',N+f'x14_c3more/data/e{x}.txt',N+f'x15_denoise/data/e{x}.txt']
    for p in c:
        if os.path.exists(p):return p
def hfile(x):
    for p in (N+f'x5_cdecay/hl/hl{x}.txt',N+f'x14_c3more/hl/hl{x}.txt',N+f'x15_denoise/hl/hl{x}.txt'):
        if os.path.exists(p):return p
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
TRAIN=[2**e for e in range(16,26)]+[10**7,2*10**7,3*10**7,2**26,10**8,2**27,2**28,340000000,430000000,2**29]
def row(x,linq=(2,6,30,210,2310),lindir='lin_train'):
    e=rd(efile(x));h=rd(hfile(x));D=e['diag']
    r=dict(x=x,kappa=e['kappa'],D=D,t3=h['n3x2_hl']/D,t4=h['d4_est']/D,se=h['d4_se']/D,w1=2*h['sumS2W']/D,psi=e['psi_odd'],tX=e.get('tX'),e=e)
    r['m0']=1+r['t3']+r['t4']
    for q in linq:
        f=f'{lindir}/l{x}_{q}.txt'
        if os.path.exists(f):
            l=rd(f);r[f'V{q}']=l['sumElin2']/D;r[f'C{q}']=l['sumcross_uw']/D
    return r
