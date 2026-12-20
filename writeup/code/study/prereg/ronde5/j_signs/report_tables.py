import sys, os, math, statistics as st
sys.argv=['x','16']
os.chdir('registered')
import predict
os.chdir('..')
from analyse import load_meas
fams=predict.fams
done=set(int(l.split()[1]) for l in open('meas.log') if l.startswith('n '))
ns=[n for n in range(16,25) if n in done]
rows=[]
print('VALIDATION')
for n in ns:
    M=load_meas('meas_%d.txt'%n); h=M['head']; a=M['adm']
    print(' n %d I %s (formula %s) sum_h A - I(I-1) = %s, inadmissible nonzero %s, sumE/base %s, kappa %s, perms %d'%(n,h['I'],h['Iformula'],h['diff'],h['inadm_nonzero'],a['sumE/base'],a['kappa'],len(M['perm'])))
print()
hdr='fam      n   corr_meas   SE_perm  null_mu  z_null | corr_R1  z_R1 | corr_R2  z_R2 | corr_P3  z_P3 | resR1/bterm resR2/bterm | |corr|n  sgncorr'
print(hdr)
out={}
for f in fams:
    fi=fams.index(f)
    for n in ns:
        M=load_meas('meas_%d.txt'%n); d=M['fam'][f]
        p=predict.pieces(f,n)
        base=p['base']; I=p['I']; nh=int(d['nh']); assert nh==p['nh']
        kF=float(d['kappaF']); kFp=float(d['kappaFp']); corr=float(d['corr'])
        denom=base*nh*math.sqrt(kF*kFp)
        Ymeas=float(d['Y']); assert abs(Ymeas/p['Y']-1)<1e-9, (f,n,Ymeas,p['Y'])
        SAA=float(d['SAA'])
        deg=4*float(d['Ak'])*(I-2) if f.startswith('a:') else p['degHL']
        R4m=SAA-deg
        resR1=(R4m-p['R4'])/denom; resR2=(R4m-(1+p['b'])*p['R4'])/denom
        cR1=corr-resR1; cR2=corr-resR2; cP3=p['rho3']*base*nh/denom
        sth=base*base*p['sdD']*(1+p['b'])/denom
        pc=[r[0][fi] for r in M['perm']]; mu=st.mean(pc); se=st.pstdev(pc)
        tot=math.sqrt(se*se+sth*sth)
        bt=p['bterm']*base*nh/denom
        z1=resR1/tot; z2=resR2/tot; z3=(corr-cP3)/tot; z0=(corr-mu)/se
        out[(f,n)]=dict(corr=corr,se=se,mu=mu,z0=z0,cR1=cR1,z1=z1,cR2=cR2,z2=z2,cP3=cP3,z3=z3,r1b=resR1/bt,r2b=resR2/bt,sth=sth,bt=bt,kF=kF,sg=M['sgn'][f])
        print('%-8s %2d %+.6f %.6f %+.5f %+6.2f | %+.5f %+7.1f | %+.5f %+6.2f | %+.5f %+6.2f | %+.3f %+.3f | %.3f %+.5f'%(f,n,corr,se,mu,z0,cR1,z1,cR2,z2,cP3,z3,resR1/bt,resR2/bt,abs(corr)*n,M['sgn'][f]))
import pickle; pickle.dump(out,open('results.pkl','wb'))
print()
for name,key in (('R1','z1'),('R2','z2'),('P3','z3'),('null (signs free)','z0')):
    bad=[(f,n,round(out[(f,n)][key],2)) for (f,n) in out if abs(out[(f,n)][key])>3]
    print('%s: %d of %d comparisons beyond 3 SE'%(name,len(bad),len(out)), bad if len(bad)<=40 else bad[:40])
print()
print('SPECTRUM (obs, perm mean, perm sd, z): cv, peakratio, corr(P,S^), corr(P,|S^|^2)')
for n in ns:
    M=load_meas('meas_%d.txt'%n)
    for lab,idx,key in (('E',1,'spec_E'),('sgn',2,'spec_sgn')):
        obs=M[key]; s=[]
        for j in range(4):
            v=[r[idx][j] for r in M['perm']]; m=st.mean(v); sd=st.pstdev(v)
            s.append('%.4g/%.4g/%.3g/z%+.1f'%(obs[j],m,sd,(obs[j]-m)/sd))
        print(' n %d %-3s '%(n,lab)+'  '.join(s))
print()
print('SIGN CORRELATIONS vs permutation null of sign(E)')
for f in fams:
    fi=fams.index(f); line=[]
    for n in ns:
        M=load_meas('meas_%d.txt'%n); v=[r[3][fi] for r in M['perm']]; m=st.mean(v); sd=st.pstdev(v)
        line.append('%d:%+.4f(z%+.1f)'%(n,M['sgn'][f],(M['sgn'][f]-m)/sd))
    print(' %-8s '%f+' '.join(line))
