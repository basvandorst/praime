# Per-pair profile Psi_cc'(lambda) in kernel units (z_mod8 normalisation: pair sum / Den / (npairs/xc)), 16-group prime bootstrap.
import sys, math, json, numpy as np
f1,f5=sys.argv[1],sys.argv[2]; js=[int(x) for x in sys.argv[3].split(',')]; tag=sys.argv[4]
d={1:np.load(f1),5:np.load(f5)}; xc=float(d[1]['xc']); NMAX=int(d[1]['NMAX'])
So={c:d[c]['S'] for c in (1,5)}; Po={c:d[c]['P'] for c in (1,5)}   # odd-only arrays: index (n-1)//2
N={c:int(d[c]['N']) for c in (1,5)}; Ng={c:d[c]['Ng'].astype(np.float64) for c in (1,5)}
idx=np.arange(NMAX+1); sq=np.ones(NMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
osf=sq&(idx%2==1); oi=np.nonzero(osf)[0]            # odd squarefree indices
oo=(oi-1)//2                                         # positions in the odd arrays
SG={c:d[c]['SG'][:,oo] for c in (1,5)}   # int16 (16, nosf); cast per group on the fly
def gsum(c,m):
    acc=np.zeros(len(oi),dtype=np.float64)
    for g in range(16):
        if m[g]: acc+=float(m[g])*SG[c][g]
    return acc
n=oi.astype(np.float64)
Phi=lambda x: x**4*np.exp(-x*x/2)
rng=np.random.default_rng(11); B=120
mult={c:rng.multinomial(16,[1/16]*16,size=B).astype(np.float32) for c in (1,5)}
res={}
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
        v=val(c,cp,So[c][oo].astype(np.float64),Po[c][oo].astype(np.float64),So[cp][oo].astype(np.float64),N[c],N[cp])
        bs=[]
        for b in range(B):
            ma=mult[c][b]; Sa=gsum(c,ma); Na=float(ma@Ng[c]); Pa=float((ma*ma)@Ng[c])/N[c]*Po[c][oo].astype(np.float64)
            if c==cp: bs.append(val(c,cp,Sa,Pa,None,Na,None))
            else:
                mb=mult[cp][b]; Sb=gsum(cp,mb); Nb=float(mb@Ng[cp]); bs.append(val(c,cp,Sa,None,Sb,Na,Nb))
        out['%d%d'%(c,cp)]=(float(v),float(np.std(bs)))
    # pooled 1 mod 4 = all pairs of the union
    Su=So[1][oo].astype(np.float64)+So[5][oo].astype(np.float64); Pu=Po[1][oo].astype(np.float64)+Po[5][oo].astype(np.float64); Nu=N[1]+N[5]
    pooled=(w*(Su*Su-Pu)).sum()/Den/(Nu*(Nu-1)/xc)
    res['%.4f'%lam]=dict(out,pooled14=float(pooled))
    print('%5.2f | %8.3f %7.3f | %8.3f %7.3f | %8.3f %7.3f | %8.3f'%(lam,*out['11'],*out['55'],*out['15'],pooled))
json.dump(dict(xc=xc,N1=N[1],N5=N[5],res=res),open('psi_%s.json'%tag,'w'),indent=1)
