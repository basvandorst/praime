import math,os,json
os.chdir('/home/bas/tien-experimenten/nacht/x29_cbands/x18copy')
_s=open('wzero.py').read();exec(_s[:_s.rindex("\nif __name__")])
os.chdir('..')
from bands import BANDS,FINE,wshare
def bandavg(f,a,b,n=400):
    s=0.0;ww=0.0
    for i in range(n):
        th=(a+(b-a)*(i+0.5)/n)/32
        s+=f(th);ww+=(1-th)
    return s/ww
def shape(f,bands):
    v=[bandavg(f,a,b) for a,b in bands]
    om=[wshare(a,b) for a,b in bands]
    m=sum(o*x for o,x in zip(om,v))
    return [x/m for x in v],m
prof={}
prof['flat']=lambda th:(1-th)
prof['unif']=lambda th:(1-th)**2
prof['largeh']=lambda th:1.0
prof['window']=lambda th:I(th,W_zero)
prof['lin_I2']=lambda th:1.0
prof['lin_poisson']=lambda th:(1-th)
out={}
for k,f in prof.items():
    s4,m=shape(f,BANDS);s8,_=shape(f,FINE)
    out[k]={'4':s4,'8':s8,'mean':m}
    print(k,'mean c-units',round(m,4),[round(x,4) for x in s4],'| fine',[round(x,3) for x in s8])
json.dump(out,open('shapes.json','w'),indent=1)
from bands import Jint
def logw(x):
    return lambda th: Jint(x,th*x,200)/x/math.log(x)**2
for x in [2.2e8]:
    s4,m=shape(logw(x),BANDS);s8,_=shape(logw(x),FINE)
    out['logw']={'4':s4,'8':s8,'mean':m}
    print('logw',x,[round(v,4) for v in s4],[round(v,4) for v in s8])
json.dump(out,open('shapes.json','w'),indent=1)
