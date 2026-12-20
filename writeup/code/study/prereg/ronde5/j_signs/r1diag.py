import sys, os, math, statistics as st
sys.argv=['x','16']
os.chdir('registered'); import predict; os.chdir('..')
from analyse import load_meas
done=set(int(l.split()[1]) for l in open('meas.log') if l.startswith('n '))
ns=[n for n in range(16,25) if n in done]
print('fam n  resR1  = (corr-P3) + linear + bterm + (degHL-deg) | check')
rat=[]
for f in predict.fams:
    for n in ns:
        M=load_meas('meas_%d.txt'%n); d=M['fam'][f]; p=predict.pieces(f,n)
        base=p['base']; I=p['I']; nh=p['nh']; kF=float(d['kappaF']); kFp=float(d['kappaFp'])
        den=base*nh*math.sqrt(kF*kFp); corr=float(d['corr'])
        deg=4*float(d['Ak'])*(I-2) if f.startswith('a:') else p['degHL']
        R4m=float(d['SAA'])-deg; resR1=(R4m-p['R4'])/den
        lin=base*(float(d['X'])-2*base*p['Y']-2*p['mu']*p['Y'])/den
        bt=p['bterm']*base*nh/den; cP3=p['rho3']*base*nh/den
        dd=(p['degHL']-deg)/den
        s=(corr-cP3)+lin+bt+dd
        rat.append(abs(lin)/abs(resR1-bt) if resR1!=bt else 0)
        if n in (18,22,23,24): print('%-8s %2d %+.4f = %+.4f %+.4f %+.4f %+.5f | %+.4f'%(f,n,resR1,corr-cP3,lin,bt,dd,s))
print('median |linear|/|resR1-bterm| =',st.median(rat))
