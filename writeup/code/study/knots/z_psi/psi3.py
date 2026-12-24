# Per-pair profile Psi_cc'(lambda) in kernel units (z_mod8 normalisation: pair sum / Den / (npairs/xc)), 16-group prime bootstrap.
import sys, math, json, numpy as np
f1,f5=sys.argv[1],sys.argv[2]; js=[int(x) for x in sys.argv[3].split(',')]; tag=sys.argv[4]
def ld(tag):
    m=np.load(tag+'_meta.npy'); return dict(S=np.load(tag+'_S.npy',mmap_mode='r'),P=np.load(tag+'_P.npy',mmap_mode='r'),SG=np.load(tag+'_SG.npy',mmap_mode='r'),Ng=np.load(tag+'_Ng.npy'),Q=np.load(tag+'_Q.npy'),xc=m[0],N=int(m[1]),NMAX=int(m[2]))
d={1:ld(f1),5:ld(f5)}; xc=float(d[1]['xc']); NMAX=int(d[1]['NMAX'])
So={c:d[c]['S'] for c in (1,5)}; Po={c:d[c]['P'] for c in (1,5)}   # odd-only arrays: index (n-1)//2
N={c:int(d[c]['N']) for c in (1,5)}; Ng={c:d[c]['Ng'].astype(np.float64) for c in (1,5)}
idx=np.arange(NMAX+1); sq=np.ones(NMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
sq[0::2]=False; oi=np.nonzero(sq)[0]; del sq, idx; import gc; gc.collect()   # odd squarefree indices
oo=(oi-1)//2                                         # positions in the odd arrays
SG={}
for c in (1,5):
    arr=np.empty((16,len(oo)),dtype=np.int16)
    for g in range(16):
        row=np.asarray(d[c]['SG'][g]); arr[g]=row[oo]; del row
    SG[c]=arr; d[c]['SG']=None
import gc; gc.collect()
def gsum(c,m):
    acc=np.zeros(len(oi),dtype=np.float32)
    for g in range(16):
        if m[g]: acc+=float(m[g])*SG[c][g]
    return acc
n=oi.astype(np.float32)
Phi=lambda x: x**4*np.exp(-x*x/2)
rng=np.random.default_rng(11); B=120
mult={c:rng.multinomial(16,[1/16]*16,size=B).astype(np.float32) for c in (1,5)}
res={}
SS={c:np.asarray(So[c])[oo].astype(np.float32) for c in (1,5)}; PP={c:np.asarray(Po[c])[oo].astype(np.float32) for c in (1,5)}
for c in (1,5): d[c]['S']=None; d[c]['P']=None
gc.collect()
print('%5s | %8s %7s | %8s %7s | %8s %7s | %8s'%('lam','Psi11','se','Psi55','se','Psi15','se','pooled14'))
for j in js:
    lam=2**(j/2); M=lam*xc
    if 6.5*M>NMAX: print('lam %.3f: NMAX too small, skip'%lam); continue
    w=Phi(n/M); Den=w.sum()
    def val(c,cp,Sa,Pa,Sb,Na,Nb):
        if c==cp: T=Sa*Sa-Pa; npairs=Na*(Na-1)
        else: T=Sa*Sb; npairs=Na*Nb
        return (w*T).sum()/Den/(npairs/xc)
    out={}
    for (c,cp) in [(1,1),(5,5),(1,5)]:
        v=val(c,cp,SS[c],PP[c],SS[cp],N[c],N[cp])
        bs=[]
        for b in range(B):
            ma=mult[c][b]; Sa=gsum(c,ma); Na=float(ma@Ng[c]); Pa=float((ma*ma)@Ng[c])/N[c]*PP[c]
            if c==cp: bs.append(val(c,cp,Sa,Pa,None,Na,None))
            else:
                mb=mult[cp][b]; Sb=gsum(cp,mb); Nb=float(mb@Ng[cp]); bs.append(val(c,cp,Sa,None,Sb,Na,Nb))
        out['%d%d'%(c,cp)]=(float(v),float(np.std(bs)))
    # pooled 1 mod 4 = all pairs of the union
    Su=SS[1]+SS[5]; Pu=PP[1]+PP[5]; Nu=N[1]+N[5]
    pooled=(w*(Su*Su-Pu)).sum()/Den/(Nu*(Nu-1)/xc)
    res['%.4f'%lam]=dict(out,pooled14=float(pooled))
    print('%5.2f | %8.3f %7.3f | %8.3f %7.3f | %8.3f %7.3f | %8.3f'%(lam,*out['11'],*out['55'],*out['15'],pooled))
json.dump(dict(xc=xc,N1=N[1],N5=N[5],res=res),open('psi_%s.json'%tag,'w'),indent=1)
