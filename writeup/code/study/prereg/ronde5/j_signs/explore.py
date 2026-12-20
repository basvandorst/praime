import sys, statistics as st
from analyse import load_meas
for fn in sys.argv[1:]:
    M=load_meas(fn)
    res=[l.strip() for l in open(fn) if l.startswith('RESID')]
    print(fn, res[0] if res else '')
    zs=[]
    for i,f in enumerate(M['fams']):
        pc=[r[0][i] for r in M['perm']]; mu=st.mean(pc); sd=st.pstdev(pc)
        c=float(M['fam'][f]['corr']); zs.append((f,c,(c-mu)/sd))
    print('  corr (z vs perm):', ' '.join('%s %+.4f(%+.1f)'%z for z in zs))
    print('  |z|>3: %d of %d'%(sum(abs(z[2])>3 for z in zs),len(zs)))
    for lab,idx,key in (('E',1,'spec_E'),('sgn',2,'spec_sgn')):
        obs=M[key]; s=[]
        for j,name in enumerate(['cv','peak','corrPS','corrPS2']):
            v=[r[idx][j] for r in M['perm']]; m=st.mean(v); sd=st.pstdev(v)
            s.append('%s %.4g (null %.4g, z %+.1f)'%(name,obs[j],m,(obs[j]-m)/sd))
        print('  spec %-3s '%lab+'; '.join(s))
