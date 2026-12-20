import math,sys,os,glob
BANDS=[(0,4),(4,9),(9,16),(16,32),(0,32)]
NM=('B1','B2','B3','B4','tot')
def rdh(f):
    d={};band={};bandex={}
    for l in open(f):
        a=l.split()
        if not a:continue
        if a[0]=='band':band[int(a[1])]=[float(v) for v in a[2:]]
        elif a[0]=='bandex':bandex[int(a[1])]=[float(v) for v in a[2:]]
        elif len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    d['band']=band;d['bandex']=bandex
    return d
def rde(f):
    d={};b={}
    for l in open(f):
        a=l.split()
        if a[0]=='bin':b[int(a[1])]=[float(v) for v in a[2:]]
        elif len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    d['bin']=b
    return d
def engine(x,z,exact,D='c1'):
    if exact:
        h=rdh(f'{D}/hlex_{x}_{z}.txt');w=h['w']
        rows=[dict(d=w*w*h['bandex'][b][4],t3=h['bandex'][b][1],t4=h['bandex'][b][0],w1=2*h['bandex'][b][2],t4sd=0.0) for b in range(32)]
        return rows,w,0.0,1
    hs=[rdh(f) for f in sorted(glob.glob(f'{D}/hlmc_{x}_{z}_*.txt'))]
    M=len(hs);w=hs[0]['w'];rows=[]
    for b in range(32):
        v=[h['band'][b][1] for h in hs];m=sum(v)/M
        rows.append(dict(d=w*w*hs[0]['band'][b][6],t3=hs[0]['band'][b][3],t4=m,w1=2*hs[0]['band'][b][4]))
    tot=[sum(h['band'][b][1] for b in range(32)) for h in hs];mt=sum(tot)/M
    se=math.sqrt(sum((t-mt)**2 for t in tot)/(M-1)/M)
    bse=[]
    for a,c in BANDS:
        tb=[sum(h['band'][b][1] for b in range(a,c)) for h in hs];mb=sum(tb)/M
        bse.append(math.sqrt(sum((t-mb)**2 for t in tb)/(M-1)/M))
    return rows,w,bse,M
def ms(v):
    n=len(v);m=sum(v)/n
    return m,math.sqrt(sum((a-m)**2 for a in v)/(n-1)/n),math.sqrt(sum((a-m)**2 for a in v)/(n-1))
def analyse(x,z,exact,D='c1',out=sys.stdout):
    rows,w,bse,M=engine(x,z,exact,D)
    files=sorted(glob.glob(f'{D}/r_{x}_{z}/s*.txt'))
    acc={nm:dict(eps=[],c=[],K=[],epsc=[],epsr=[],cross=[]) for nm in NM}
    for f in files:
        e=rde(f)
        Dreal=e['diag']
        for nm,(a,b) in zip(NM,BANDS):
            E2=sum(e['bin'][i][0] for i in range(a,b));L2=sum(e['bin'][i][4] for i in range(a,b));LE=sum(e['bin'][i][5] for i in range(a,b));HL2=sum(e['bin'][i][6] for i in range(a,b))
            d=sum(r['d'] for r in rows[a:b]);t3=sum(r['t3'] for r in rows[a:b]);t4=sum(r['t4'] for r in rows[a:b]);w1=sum(r['w1'] for r in rows[a:b])
            if nm=='tot':
                sw=sum(e['bin'][i][2] for i in range(32));assert abs(w*w*sw/d-1)<1e-9,(w*w*sw,d)
                Dtot=d
            c=(E2-d-t3-t4)/w1;K=(L2-HL2)/w1
            acc[nm]['c'].append(c);acc[nm]['K'].append(K)
            acc[nm]['eps'].append(-100*(c-K)*w1/d)
            acc[nm]['epsc'].append(-100*c*w1/d)
            dtot=sum(r['d'] for r in rows)
            acc[nm]['epsr'].append(-100*(E2*dtot/Dreal-L2*dtot/Dreal+HL2-d-t3-t4)/d)
            acc[nm]['cross'].append(2*(LE-L2)/w1)
    res={}
    for i,nm in enumerate(NM):
        a,b=BANDS[i]
        d=sum(r['d'] for r in rows[a:b]);w1=sum(r['w1'] for r in rows[a:b])
        eng_eps=100*bse[i]/d if not exact else 0.0
        eng_c=bse[i]/w1 if not exact else 0.0
        q={}
        for k in ('eps','c','K','epsc','epsr','cross'):
            m,se,sd=ms(acc[nm][k]);q[k]=(m,se,sd)
        q['eng_eps']=eng_eps;q['eng_c']=eng_c;q['n']=len(files);q['w1_over_d']=w1/d
        t3=sum(r['t3'] for r in rows[a:b]);t4=sum(r['t4'] for r in rows[a:b])
        q['T3']=t3/d;q['T4']=t4/d
        res[nm]=q
    t=res['tot']
    print('x=%d z=%d w=%.4f mode=%s n=%d M=%d | W1/D %.5f T3 %.4f T4 %.4f'%(x,z,w,'exact' if exact else 'MC',t['n'],M,t['w1_over_d'],t['T3'],t['T4']),file=out)
    for nm in NM:
        q=res[nm]
        print('   %-3s eps_null %+.4f +- %.4f (engine %.4f; sd single %.3f) | c_null %+.4f +- %.4f (eng %.4f) | K_first_null(W=2) %+.4f +- %.4f | eps without L %+.4f +- %.4f | eps ratio-conv %+.4f | cross %+.4f +- %.4f'%(nm,q['eps'][0],q['eps'][1],q['eng_eps'],q['eps'][2],q['c'][0],q['c'][1],q['eng_c'],q['K'][0],q['K'][1],q['epsc'][0],q['epsc'][1],q['epsr'][0],q['cross'][0],q['cross'][1]),file=out)
    return res
def pool(rs,key,engkey):
    n=len(rs)
    m=sum(r['tot'][key][0] for r in rs)/n
    sd=math.sqrt(sum(r['tot'][key][1]**2+r['tot'][engkey]**2 for r in rs))/n
    return m,sd
def rule(eps,sd,c,csd):
    if abs(eps)>2.58*sd and abs(eps)>0.5:return 'BIASED'
    if abs(eps)<=0.35 and abs(eps)<=2.58*sd and abs(c)<0.2 and sd<=0.25:return 'UNBIASED'
    return 'UNDECIDED'
if __name__=='__main__':
    out=open('verdict_x35_1.txt','w')
    class T:
        def write(self,s):sys.stdout.write(s);out.write(s)
    tee=T()
    for name,xs,exact in (('EXACT',[(131072,719),(262144,1061),(524288,1579)],True),('MC',[(1048576,2351),(4194304,5153)],False)):
        rs=[analyse(x,z,exact,out=tee) for x,z in xs]
        eps,sd=pool(rs,'eps','eng_eps');c,csd=pool(rs,'c','eng_c');K,Ksd=pool(rs,'K','eng_c')
        epsc,epscsd=pool(rs,'epsc','eng_eps')
        print('REGIME %s: pooled eps_null = %+.4f +- %.4f percent of D (%.2f sd); pooled c_null = %+.4f +- %.4f; eps without L subtraction %+.4f +- %.4f -> %s'%(name,eps,sd,eps/sd,c,csd,epsc,epscsd,rule(eps,sd,c,csd)),file=tee)
    # P2: MC engine against exact engine, truncated product, x = 2^18
    ex,w,_,_=engine(262144,1061,True);mc,w,bse,M=engine(262144,1061,False)
    for i,nm in enumerate(NM):
        a,b=BANDS[i];d=sum(r['d'] for r in ex[a:b])
        de=sum(r['t4'] for r in mc[a:b])-sum(r['t4'] for r in ex[a:b])
        print('P2 %-3s MC - exact T4 at x=262144 z=1061 (M=%d): %+.4f +- %.4f percent of D'%(nm,M,100*de/d,100*bse[i]/d),file=tee)
        if nm=='tot':
            v=100*de/d;s=100*bse[i]/d
            print('P2 verdict:', 'PASS' if abs(v)<=2.58*s and abs(v)<=0.2 else 'FAIL',file=tee)
