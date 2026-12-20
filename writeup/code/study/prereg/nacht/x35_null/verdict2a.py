import math,sys
def load(f):
    R=[]
    for l in open(f):
        a=l.split();assert a[0]=='R'
        v=[float(q) for q in a[3:]]
        R.append(dict(diag=float(a[2]),E2=v[0:5],L2=v[5:10],LE=v[10:15],HL2=v[15:20]))
    return R
def primes_to(z):
    return [p for p in range(3,z+1,2) if all(p%q for q in range(3,int(p**.5)+1,2))]
def one(x,z0,out,D='c2'):
    P=load(f'{D}/bpin_{x}_{z0}.txt')[0];T=load(f'{D}/btr_{x}_{z0}.txt');n=len(T)
    w0=2.0;S=1.0
    for p in primes_to(z0):w0*=p/(p-1)
    wt=math.log(x);q=w0/wt
    def mssd(v):
        m=sum(v)/n;return m,math.sqrt(sum((a-m)**2 for a in v)/(n-1))
    De,_=mssd([t['diag'] for t in T])
    res={}
    for g,nm in enumerate(('B1','B2','B3','B4','tot')):
        mE,sE=mssd([t['E2'][g] for t in T]);mQ,sQ=mssd([t['E2'][g]-t['L2'][g] for t in T])
        res[nm]=dict(eps_E=-100*q*q*(P['E2'][g]-mE)/De,sd_E=100*q*q*sE/De,z_E=(P['E2'][g]-mE)/sE,
                     eps_Q=-100*q*q*((P['E2'][g]-P['L2'][g])-mQ)/De,sd_Q=100*q*q*sQ/De,z_Q=((P['E2'][g]-P['L2'][g])-mQ)/sQ,
                     hl2chk=(sum(t['L2'][g] for t in T)/n)/T[0]['HL2'][g] if T[0]['HL2'][g] else 0)
    dterm=-100*(1-q*q)*(P['diag']-De)/De
    t=res['tot']
    print('x=%d z0=%d u=%.2f w0=%.3f q^2=%.3f n_tr=%d | eps_hyb (L2-subtracted) %+.4f percent of D_hyb [translate sd %.4f, z %+.2f] | without L subtraction %+.4f [sd %.4f, z %+.2f] | diagonal term %+.4f | kappa_z0 %.5f | mean L2/HL2 %.4f'%(x,z0,math.log(x)/math.log(z0),w0,q*q,n,t['eps_Q'],t['sd_Q'],t['z_Q'],t['eps_E'],t['sd_E'],t['z_E'],dterm,sum(a['E2'][4] for a in T)/n/De,t['hl2chk']),file=out)
    print('      bands eps_hyb (L2-subtracted): '+' '.join('%+.4f(z %+.1f)'%(res[b]['eps_Q'],res[b]['z_Q']) for b in ('B1','B2','B3','B4')),file=out)
    return t['eps_Q'],math.log(x)/math.log(z0),t['z_Q'],t['sd_Q'],t['eps_E']
if __name__=='__main__':
    f=open('verdict_x35_2a.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    tee=Tee()
    allr=[]
    for x,zs in ((262144,(13,19,31,47,61,101)),(1048576,(13,19,31,47,61,101)),(4194304,(13,31,47,101))):
        for z0 in zs:allr.append((x,z0)+one(x,z0,tee))
    sel=[r for r in allr if r[3]>=4.0]
    mx=max(abs(r[2]) for r in sel)
    big=[r for r in sel if r[2]>=0.5 and r[4]<=-2.58]
    vd='SMALL-PRIME ORIGIN' if big else ('NOT FROM SMALL PRIMES' if mx<=0.35 else 'UNDECIDED')
    print('VERDICT 2a (cases with u >= 4: %d): max |eps_hyb| = %.4f percent -> %s'%(len(sel),mx,vd),file=tee)
