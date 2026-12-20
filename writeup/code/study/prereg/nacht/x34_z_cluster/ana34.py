import sys,math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
import ana29
from hlprof import binvals,wshare,PRODINF,BANDS
X29='/home/bas/tien-experimenten/nacht/x29_cbands/'
WS=(2,6,30,210,2310,30030)
def rdtr(f):
    d={'bin':{},'l':{}}
    for l in open(f):
        a=l.split()
        if a[0]=='bin':d['bin'][int(a[1])]=(float(a[2]),float(a[3]))
        elif a[0]=='lbin':d['l'].setdefault(int(a[1]),{})[int(a[2])]=(float(a[3]),float(a[4]))
        elif len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    return d
HLB={W:binvals(W) for W in WS}
def hl_c(W,a,b):
    return -sum(HLB[W][a:b])/(PRODINF*sum(wshare(i) for i in range(a,b)))
def analyse(x,trf,ef,lf,hf,groups):
    rows,g=ana29.perbin(x,ef,lf,hf)
    t=rdtr(trf);D=g['D']
    out=[]
    for a,b in groups:
        q=ana29.agg(rows,a,b)
        w1=sum(t['bin'][i][1] for i in range(a,b))
        e2=sum(t['bin'][i][0] for i in range(a,b))
        rec=dict(craw=q['craw'],se=q['ct4'],w1chk=w1/D/q['w1'],e2chk=e2/D/q['E2'])
        for W in WS:
            if W not in t['l']:continue
            L2=sum(t['l'][W][i][0] for i in range(a,b));LE=sum(t['l'][W][i][1] for i in range(a,b))
            rec[W]=dict(L2=L2/w1,LQ2=2*(LE-L2)/w1,hl=hl_c(W,a,b))
            rec[W]['K']=rec[W]['L2']+rec[W]['hl']
            rec[W]['r']=rec['craw']-rec[W]['L2']-rec[W]['LQ2']-rec[W]['hl']
        out.append(rec)
    return out
if __name__=='__main__':
    XS=[1048576,1482880,2097152,2965824,4194304,5931648,8388608]
    groups=BANDS+[(0,32)]
    acc={}
    for x in XS:
        o=analyse(x,f'trd/t{x}.txt',X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hl{x}.txt',groups)
        print(x,'c_raw bands',[round(r['craw'],3) for r in o[:4]],'tot',round(o[4]['craw'],3),'chk',round(o[4]['w1chk'],5),round(o[4]['e2chk'],6))
        for W in WS:
            print('   W=%-6d K_first %s tot %.3f | r %s tot %.3f'%(W,[round(r[W]['K'],3) for r in o[:4]],o[4][W]['K'],[round(r[W]['r'],3) for r in o[:4]],o[4][W]['r']))
            for i,r in enumerate(o):
                acc.setdefault((W,i),[]).append((r[W]['K'],r[W]['r'],r['craw'],r[W]['L2']))
    print('MEAN over',len(XS),'x')
    for W in WS:
        def ms(i,k):
            v=[t[k] for t in acc[(W,i)]];m=sum(v)/len(v);s=math.sqrt(sum((a-m)**2 for a in v)/(len(v)-1)/len(v));return m,s
        print('W=%-6d L2 tot %.3f  K_first %s tot %.3f+-%.3f | r %s tot %.3f+-%.3f'%(W,ms(4,3)[0],['%.2f'%ms(i,0)[0] for i in range(4)],ms(4,0)[0],ms(4,0)[1],['%.2f+-%.2f'%ms(i,1) for i in range(4)],ms(4,1)[0],ms(4,1)[1]))
    print('c_raw mean bands',['%.3f'%(sum(t[2] for t in acc[(2,i)])/len(XS)) for i in range(5)])
