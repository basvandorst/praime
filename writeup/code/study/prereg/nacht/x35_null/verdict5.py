import math,sys,os
def load(f):
    R=[]
    for l in open(f):
        a=l.split();i=a.index('W');d={}
        while i<len(a):
            d[int(a[i+1])]=(float(a[i+2]),float(a[i+3]));i+=4
        R.append(d)
    return R
def one(x,z0,out,D='c5'):
    P=load(f'{D}/wpin_{x}_{z0}.txt')[0];T=load(f'{D}/wtr_{x}_{z0}.txt');n=len(T)
    u=math.log(x)/math.log(z0);res={}
    line='x=2^%d z0=%-3d u=%.2f n=%d'%(round(math.log2(x)),z0,u,n)
    for W in (2,210,2310):
        for k,lab in ((1,'Q'),(0,'L')):
            v=[t[W][k] for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=P[W][k]
            rank=sum(1 for a in v if a<p)
            res[(W,lab)]=(p/m,(p-m)/sd,rank,n)
        q=res[(W,'Q')];l=res[(W,'L')]
        line+=' | W=%d: sum Q_W^2 pinned/mean %.3f z %+.2f rank %d; sum L_W^2 pinned/mean %.3f rank %d'%(W,q[0],q[1],q[2],l[0],l[2])
    print(line,file=out)
    return u,res
if __name__=='__main__':
    f=open('verdict_x35_5.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    out=Tee()
    R=[]
    for x,zs in ((262144,(19,31,47,61,101)),(1048576,(31,41,47,61,101)),(4194304,(47,71))):
        for z0 in zs:R.append(one(x,z0,out))
    A=[r for u,r in R if 3.55<=u<=4.3]
    for W in (210,2310):
        low=sum(1 for r in A if r[(W,'Q')][2]<=0.05*r[(W,'Q')][3]);mid=sum(1 for r in A if 0.05*r[(W,'Q')][3]<r[(W,'Q')][2]<0.95*r[(W,'Q')][3])
        vd='TYPICAL (the W = 2 deficit is linear-mode physics)' if mid>=len(A)-1 else ('ORIGIN DEFICIT in the bilinear part' if low>=len(A)-2 else 'MIXED')
        print('P5 W=%d: of %d cases with 3.55 <= u <= 4.3: %d in the lowest 5 percent, %d in the middle 90 percent -> %s'%(W,len(A),low,mid,vd),file=out)
