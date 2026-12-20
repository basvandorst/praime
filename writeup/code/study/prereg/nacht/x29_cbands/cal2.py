from ana29 import *
import json
from bands import wshare
KS=json.load(open('kshare.json'));KTH=1.771
XS=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
def bandvals(x,ef,lf,hf,bands,shares,exact=False):
    rows,g=perbin(x,ef,lf,hf,exact)
    tot=agg(rows,0,32);res=[]
    for (a,b),s in zip(bands,shares):
        q=agg(rows,a,b)
        q['clin']=KTH*s*g['x2D']/q['w1'];q['ccorr']=q['cnl']+q['clin']
        res.append(q)
    tot['clin']=KTH*g['x2D']/tot['w1'];tot['ccorr']=tot['cnl']+tot['clin']
    return res,tot,g
if __name__=='__main__':
    data=[]
    for x in XS:
        r,t,g=bandvals(x,f'cal/e{x}.txt',f'cal/l{x}.txt',f'cal/hl{x}.txt',BANDS,KS['share4'])
        data.append((x,r,t))
        print(x,round(t['ccorr'],3),[round(q['ccorr'],3) for q in r],'cnl',[round(q['cnl'],3) for q in r])
    out={}
    for i in range(4):
        L=[1/math.log(x) for x,_,_ in data];y=[r[i]['ccorr'] for _,r,_ in data];wk=[r[i]['w1'] for _,r,_ in data];mc=[r[i]['ct4'] for _,r,_ in data]
        n=len(L);mL=sum(L)/n;my=sum(y)/n
        bb=sum((l-mL)*(v-my) for l,v in zip(L,y))/sum((l-mL)**2 for l in L);aa=my-bb*mL
        resk=[(v-aa-bb*l)*w for l,v,w in zip(L,y,wk)]
        rmsk=math.sqrt(sum(v*v for v in resk)/(n-2))
        mck=math.sqrt(sum((m*w)**2 for m,w in zip(mc,wk))/n)
        intk=math.sqrt(max(rmsk**2-(1.25*mck)**2,0))
        sem=math.sqrt(sum((v-my)**2 for v in y)/(n-1)/n)
        out[i]=dict(mean=my,sem=sem,a=aa,b=bb,rms_kappa=rmsk,mc_kappa=mck,int_kappa=intk)
        print('band',i,'mean',round(my,3),'+-',round(sem,3),'fit a',round(aa,2),'b',round(bb,1),'rms kappa',f'{rmsk:.2e}','mc',f'{mck:.2e}','int',f'{intk:.2e}')
    T=[t['ccorr'] for _,_,t in data];mt=sum(T)/len(T)
    print('total mean',round(mt,3),'sem',round(math.sqrt(sum((v-mt)**2 for v in T)/(len(T)-1)/len(T)),3))
    json.dump({'bands':out,'total_mean':mt},open('cal2_out.json','w'),indent=1)
