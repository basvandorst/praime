import math,itertools,sys
G=0.5772156649015329;TWOB=G+math.log(2*math.pi)
ZHL=-3.2761
def primes_of(W):
    ps=[];p=3;w=W
    while w%2==0:w//=2
    while w>1:
        if w%p==0:
            ps.append(p)
            while w%p==0:w//=p
        p+=2
    return ps
def hl_L2(W):
    ps=primes_of(W)
    prod=1.0
    for p in ps:prod*=1+1/(p-1)**3
    tot=ZHL*prod;ch=0.0
    for k in range(1,len(ps)+1):
        for c in itertools.combinations(ps,k):
            q=1;w=1.0;ns=1
            for p in c:
                q*=p;w*=p/((p-1)**3+1);ns*=(p-2)
            rest=1.0
            for p in ps:
                if p not in c:rest*=1+1/(p-1)**3
            beta=math.log(q)-TWOB
            ch+=w*rest*(ns*(beta+0.5)+(-1)**k*(beta-1+math.log(2))/2)
    return tot,ch,prod
if __name__=='__main__':
    PRODINF=1.0
    for p in range(3,200000,2):
        if all(p%d for d in range(3,int(p**.5)+1,2)):PRODINF*=1+1/(p-1)**3
    print('prod_inf',PRODINF)
    for W in (2,6,30,210,2310,30030):
        t,c,pr=hl_L2(W)
        print(W,'HL[L2]/(2x^2): principal %.4f chars %.4f total %.4f  -> -HL/W1 %.4f'%(t,c,t+c,-(t+c)/PRODINF))
