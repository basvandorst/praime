import sys
from anq import load
def info(fn):
    d=load(fn); q=d['q']; n=d['n']; N=d['N']; I=d['I']; base=I*I/N
    tS=sum(c['tS'] for c in d['cls'].values())
    o=dict(q=q,n=n,N=N,I=I,id_tw=N-tS-n-q/(q-1),id_G=N-d['gS']-1/(q-1),top=(d['cls'][n-1]['tA']-base*d['cls'][n-1]['tS'])/base,
           second=(d['cls'][n-2]['tA']-base*d['cls'][n-2]['tS'])/base,total=sum(c['tA']-base*c['tS'] for c in d['cls'].values())/base,ksr_tw=d['ksr_tw'],ksr_G=d['ksr_G'])
    if 'HL4' in d:
        o.update(c=d['c_tot'],lam_tw=d['lam_tw'],lam_G=d['lam_G'],r=d['r'])
        pr=d['prof']; cmean=6*q/(q-1)
        w=[pr[j]['Hfrac'] for j in range(n)]; cqbar=sum(w[j]*pr[j]['cq'] for j in range(n))/sum(w)
        o['Vflat']=sum(w[j]*(pr[j]['c_raw']-cmean)**2 for j in range(n)); o['Vline']=sum(w[j]*(pr[j]['cq']-cqbar)**2 for j in range(n)); o['cqbar']=cqbar
    return o
if __name__=='__main__':
    for fn in sys.argv[1:]:
        o=info(fn)
        s="q %2d n %2d I %d | id_tw %+.2e id_G %+.2e | top %.4f second %.4f (1/q=%.3f) total %.4f | ksr_tw %.3f ksr_G %.3f"%(o['q'],o['n'],o['I'],o['id_tw'],o['id_G'],o['top'],o['second'],1/o['q'],o['total'],o['ksr_tw'],o['ksr_G'])
        if 'c' in o: s+=" | c %.3f lam_tw %.3f lam_G %.3f r %.3f Vline/Vflat %.4f cqbar %.3f"%(o['c'],o['lam_tw'],o['lam_G'],o['r'],o['Vline']/o['Vflat'],o['cqbar'])
        print(s)
