import math,sys
import verdict1 as v
NM=v.NM;BANDS=v.BANDS
def load(f,tr):
    R=[]
    for l in open(f):
        a=l.split()
        if tr:t=int(a[0]);a=a[1:]
        else:t=0
        assert a[0]=='R'
        vals=[float(q) for q in a[3:]]
        R.append((t,float(a[2]),vals[0:5],vals[5:10],vals[10:15],vals[15:20]))
    return R
def stats(R,rows,g):
    a,b=BANDS[g]
    d=sum(r['d'] for r in rows[a:b]);t3=sum(r['t3'] for r in rows[a:b]);t4=sum(r['t4'] for r in rows[a:b]);w1=sum(r['w1'] for r in rows[a:b])
    out=[]
    for t,diag,E2,L2,LE,HL2 in R:
        c=(E2[g]-d-t3-t4)/w1;K=(L2[g]-HL2[g])/w1
        out.append((t,-100*(c-K)*w1/d,c,K))
    return out
def ms(x):
    n=len(x);m=sum(x)/n
    return m,(math.sqrt(sum((a-m)**2 for a in x)/(n-1)/n) if n>1 else 0.0)
def one(x,z,z0,out,D1='c1',D2='c2'):
    rows,w,bse,M=v.engine(x,z,False,D1)
    P=load(f'{D2}/pin_{x}_{z0}.txt',False);T=load(f'{D2}/tr_{x}_{z0}.txt',True)
    res=None
    for g,nm in enumerate(NM):
        sp=stats(P,rows,g);st=stats(T,rows,g)
        line='x=%d z0=%d %-3s'%(x,z0,nm)
        for k,lab in ((1,'eps'),(2,'c'),(3,'K2')):
            mp,sep=ms([r[k] for r in sp])
            ts=sorted(set(r[0] for r in st))
            tm=[ms([r[k] for r in st if r[0]==t]) for t in ts]
            Mtr=sum(m for m,_ in tm)/len(tm)
            vb=sum((m-Mtr)**2 for m,_ in tm)/(len(tm)-1)
            within=sum(s*s for _,s in tm)/len(tm)
            sb2=max(0.0,vb-within)
            sd=math.sqrt(sb2+sep*sep+vb/len(tm))
            D=mp-Mtr
            line+=' | %s pinned %+.4f +- %.4f, translates %+.4f +- %.4f (between sd %.4f), Delta %+.4f +- %.4f'%(lab,mp,sep,Mtr,math.sqrt(vb/len(tm)),math.sqrt(sb2),D,sd)
            if nm=='tot' and k==1:res=(D,sd,mp,sep,Mtr,math.sqrt(vb/len(tm)))
        print(line,file=out)
    D,sd=res[0],res[1]
    if D>=0.5 and D>2.58*sd:vd='EPS-LIKE'
    elif D<=-0.5 and -D>2.58*sd:vd='OPPOSITE'
    elif abs(D)<=0.35 and abs(D)<=2.58*sd and sd<=0.25:vd='NO-EFFECT'
    else:vd='UNDECIDED'
    print('VERDICT x=%d z0=%d: Delta eps = %+.4f +- %.4f percent of D (%.2f sd) -> %s'%(x,z0,D,sd,D/sd if sd>0 else 0,vd),file=out)
    return vd
if __name__=='__main__':
    f=open('verdict_x35_2b.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    tee=Tee()
    vs=[one(x,z,z0,tee) for x,z,z0 in ((1048576,2351,31),)]
    print('ALL:',vs,file=tee)
