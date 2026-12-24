# Fourth-cumulant profile from per-group column sums.
# usage: analyze4.py cell.npz [big.npz] label
# Exact decomposition per column (weights w_p, here group multiplicities):
#   S^4 = W4 + 3(W2^2 - W4) + 6[W2 S^2 - 2 S S3 + 2 W4 - W2^2] + D4,
# with W2 = sum w^2 (over primes coprime to k), W4 = sum w^4, S3 = sum w^3 chi, D4 = sum over ordered 4-tuples
# of distinct primes of w_a w_b w_c w_d chi_a chi_b chi_c chi_d.  Unweighted: D4 = S^4 + 3P^2 - 10P - 6(P-2) S^2.
# Independent signs: E[S^2] = P, E[S^4] = 3P^2 - 2P, E[D4] = 0.
# Reported per bin (means over k in the bin):
#   V   = E[(S^2 - P)/P]                       pair term per column, relative
#   D4r = E[D4]/P^2                             four-distinct term, per pair-of-pairs
#   W   = 3 V^2                                 Wick (Gaussian field with the bin's pair covariance) for D4r
#   R4  = D4r - W                               connected four-point remainder
#   X   = E[D4]/P                               the 9hh-addendum normalisation (X = (kappa4_c + 2N)/N up to -12V - 3 N V^2)
#   C4  = E[S^4 - 3P^2 + 2P]/P^2                the directive's definition
# Errors: 16-group bootstrap (200 resamples) over prime groups with multiplicities, using the weighted identities.
import sys, math, numpy as np
rng=np.random.default_rng(7)
def stats(SG,PG,sel_groups,kidx):
    SG=SG[sel_groups][:,kidx].astype(np.float64); PG=PG[sel_groups][:,kidx].astype(np.float64)
    G=SG.shape[0]
    def one(w):
        w=w.astype(np.float64)
        S=(w[:,None]*SG).sum(0); S3=((w**3)[:,None]*SG).sum(0)
        W2=((w**2)[:,None]*PG).sum(0); W4=((w**4)[:,None]*PG).sum(0)
        P=(w[:,None]*PG).sum(0)   # effective count (used for normalisation)
        D4=S**4-W4-3*(W2**2-W4)-6*(W2*S**2-2*S*S3+2*W4-W2**2)
        T=S**2-W2
        V=np.mean(T/W2); D4r=np.mean(D4/W2**2); X=np.mean(D4/W2); C4=np.mean((S**4-3*W2**2+2*W2)/W2**2)
        return np.array([V,D4r,3*V*V,D4r-3*V*V,X,C4])
    m=one(np.ones(G))
    B=np.array([one(np.bincount(rng.integers(0,G,G),minlength=G)) for _ in range(200)])
    return m,B.std(0)
names=['V','D4r','Wick','R4','X','C4']
def run(f,big,label):
    d=np.load(f); SG=d['SG']; PG=d['PG']; xc=float(d['xc']); N=int(d['N'])
    nodd=SG.shape[1]; k=2*np.arange(nodd)+1; r=k/xc
    edges=0.1*2**(np.arange(0,20)/3.0); edges=edges[edges<=9.5]
    # squarefree odd k only
    sf=np.ones(nodd,dtype=bool)
    q=3
    while q*q<=k[-1]:
        sf[(q*q-1)//2::q*q]=False   # odd multiples of q^2 have odd-index (q^2-1)/2 + j q^2
        q+=2
    out=[]
    for cls,groups in [('all',list(range(16))),('1mod8',list(range(8))),('5mod8',list(range(8,16)))]:
        print('== %s class %s: N=%d'%(label,cls,int(d['Ng'][groups].sum())))
        print('%-14s %8s'%('r-bin','n_k')+''.join(' %10s %8s'%(n,'se') for n in names))
        for i in range(len(edges)-1):
            kidx=np.where(sf&(r>=edges[i])&(r<edges[i+1]))[0]
            if len(kidx)<20: continue
            m,s=stats(SG,PG,groups,kidx)
            print('[%5.3f,%5.3f) %8d'%(edges[i],edges[i+1],len(kidx))+''.join(' %10.4f %8.4f'%(a,b) for a,b in zip(m,s)))
            out.append((cls,edges[i],edges[i+1],len(kidx))+tuple(m)+tuple(s))
    if big:
        b=np.load(big); SGb=b['SG']; PGb=b['PG']; kb=b['k']; lam=kb/xc**2
        e4=np.array([0.5,0.707,1.0,1.414,2.0,2.828,4.0])
        for cls,groups in [('all',list(range(16))),('1mod8',list(range(8))),('5mod8',list(range(8,16)))]:
            print('== %s four-prime scale, class %s'%(label,cls))
            print('%-14s %8s'%('lam4-bin','n_k')+''.join(' %10s %8s'%(n,'se') for n in names))
            for i in range(len(e4)-1):
                kidx=np.where((lam>=e4[i])&(lam<e4[i+1]))[0]
                if len(kidx)<20: continue
                m,s=stats(SGb,PGb,groups,kidx)
                print('[%5.3f,%5.3f) %8d'%(e4[i],e4[i+1],len(kidx))+''.join(' %10.4f %8.4f'%(a,b) for a,b in zip(m,s)))
                out.append((cls+'_4',e4[i],e4[i+1],len(kidx))+tuple(m)+tuple(s))
    np.save(label+'_table.npy',np.array(out,dtype=object),allow_pickle=True)
if __name__=='__main__':
    f=sys.argv[1]; big=sys.argv[2] if len(sys.argv)>3 else None; label=sys.argv[-1]
    run(f,big,label)
