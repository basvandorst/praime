import math
G=0.5772156649015329;b=(G+math.log(2*math.pi))/2
def solve_kappa():
    def g(k):
        v0=1/(1+k);n=20000;s=0
        for i in range(n):
            u=v0+(1-v0)*(i+0.5)/n;s+=0.5*math.log((1-u)/u)+b
        return s*(1-v0)/n
    lo,hi=0.05,2.0
    for _ in range(60):
        m=(lo+hi)/2
        if g(m)>0:lo=m
        else:hi=m
    return (lo+hi)/2
def ordered(A,B,k,beta,n=4000):
    a0,a1=A;b0,b1=B;s=0
    for i in range(n):
        p=a0+(a1-a0)*(i+0.5)/n
        lo=max(b0,p*(1+k),p);hi=b1
        v=0
        if hi>lo:v+=0.5*math.log((hi-p)/(lo-p))
        q=p*(1+k)
        if b0<=q<=b1 and q>p:v+=beta
        s+=v
    return s*(a1-a0)/n
def region(A,B,k,beta):
    return ordered(A,B,k,beta)+ordered(B,A,k,beta)
def cval(k,beta,nt=200):
    s=0
    for j in range(nt):
        th=(j+0.5)/nt;w=1-th
        I=region((0,w),(0,w),k,beta)+region((th,1),(th,1),k,beta)+region((0,w),(th,1),k,beta)+region((th,1),(0,w),k,beta)
        s+=I/2
    return s/nt
if __name__=='__main__':
    k=solve_kappa();beta=b+0.5*math.log(k)
    print('b',b,'kappa',k,'beta',beta)
    print('c_kappa_model',cval(k,beta,100))
