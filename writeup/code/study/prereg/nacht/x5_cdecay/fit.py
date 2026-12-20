import math,sys
X=int(sys.argv[1]); rows=[l.split() for l in open(sys.argv[2])]
TWO_C2=1.32032363169373914785562422002911155686524672056946682
def fac(n):
    ps=[];p=2
    while p*p<=n:
        if n%p==0:
            ps.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:ps.append(n)
    return ps
data=[]
for j,r,w in rows:
    j=int(j);r=float(r);Y=X-2*j
    ps=[p for p in fac(j) if p>2]
    S=TWO_C2
    for p in ps:S*=(p-1)/(p-2)
    y=r/(S*S*Y)
    L=math.log(Y)
    f=[1.0,L,sum(math.log(p)/(p-1) for p in ps),sum(math.log(p)*p/(p-1)**2 for p in ps), 1.0 if j%3==0 else 0.0, sum(math.log(p)/(p-2) for p in ps if p>=5),sum(1/p for p in ps)]
    data.append((y,f,S,Y))
def lsq(cols):
    n=len(cols)
    A=[[0.0]*n for _ in range(n)];b=[0.0]*n
    for y,f,S,Y in data:
        v=[f[c] for c in cols]
        for i in range(n):
            b[i]+=v[i]*y
            for k in range(n):A[i][k]+=v[i]*v[k]
    for i in range(n):
        piv=A[i][i]
        for k in range(i+1,n):
            m=A[k][i]/piv
            for t in range(n):A[k][t]-=m*A[i][t]
            b[k]-=m*b[i]
    x=[0.0]*n
    for i in reversed(range(n)):
        x[i]=(b[i]-sum(A[i][k]*x[k] for k in range(i+1,n)))/A[i][i]
    res=[y-sum(x[k]*f[c] for k,c in enumerate(cols)) for y,f,S,Y in data]
    sd=math.sqrt(sum(e*e for e in res)/len(res))
    return x,sd
ys=[d[0] for d in data];m=sum(ys)/len(ys)
print("raw sd",math.sqrt(sum((y-m)**2 for y in ys)/len(ys)),"mean",m)
for cols in ([0,1],[0,1,2],[0,1,3],[0,1,2,4],[0,1,3,4],[0,1,2,3,4],[0,1,5,4],[0,1,2,3,4,6]):
    x,sd=lsq(cols);print(cols,["%.4f"%v for v in x],"sd %.5f"%sd)
for d in data:
    y,f,S,Y=d
    ps=None
    f.append(math.log(Y)**2); f.append(Y/X); f.append((Y/X)**2); f.append(f[3]*math.log(Y))
for cols in ([0,1,3,4,7],[0,1,3,4,8],[0,1,3,4,8,9],[0,1,3,4,10],[0,1,3,4,8,9,10]):
    x,sd=lsq(cols);print(cols,["%.4f"%v for v in x],"sd %.5f"%sd)
