import math
BANDS=[(0,4),(4,9),(9,16),(16,32)]
FINE=[(4*i,4*i+4) for i in range(8)]
def wshare(a,b):
    return ((1-a/32)**2-(1-b/32)**2)
def Jint(x,h,n=400):
    w=x-h
    if w<=0:return 0.0
    s=0.0
    for i in range(n):
        t=w*((i+0.5)/n)**2
        dt=w*2*(i+0.5)/n/n
        s+=math.log(t)*math.log(t+h)*dt
    return s
def dshares(x,nb=32,sub=8):
    v=[]
    for b in range(nb):
        s=0.0
        for k in range(sub):
            th=(b+(k+0.5)/sub)/nb
            s+=Jint(x,th*x)
        v.append(s)
    t=sum(v)
    return [a/t for a in v]
if __name__=='__main__':
    print('W1 shares',[round(wshare(a,b),4) for a,b in BANDS])
    for x in [2**20,2**24,2.2e8]:
        d=dshares(x)
        print(x,[round(sum(d[a:b]),6) for a,b in BANDS])
