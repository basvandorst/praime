import math
N=10**7
s=bytearray([1])*(N+1); s[0]=s[1]=0
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
P=[i for i in range(N+1) if s[i]]
for lim in (10**6,10**7):
    Q=[p for p in P if 5<p<=lim]
    same=sum(1 for a,b in zip(Q,Q[1:]) if a%10==b%10)
    print(lim,'pairs',len(Q)-1,'same digit',same,round(same/(len(Q)-1),4))
    tw=sum(1 for a,b in zip(P,P[1:]) if b-a==2 and b<=lim)
    C2=0.6601618158
    n=200000;a=2.0;h=(lim-a)/n
    integ=sum(h/math.log(a+(i+.5)*h)**2 for i in range(n))
    print(' twins',tw,'HL',round(2*C2*integ))
    g=[b-a for a,b in zip(Q,Q[1:])]
    eq=sum(1 for a,b in zip(g,g[1:]) if a==b); print(' equal consecutive gaps',eq,round(eq/(len(g)-1),4))
    m=sum(g)/len(g);v=sum((x-m)**2 for x in g)/len(g);c=sum((a-m)*(b-m) for a,b in zip(g,g[1:]))/(len(g)-1)/v;print(' lag1 corr',round(c,4))
Q=[p for p in P if p>5 and p%10==1 and p<10**6]
idx={p:i for i,p in enumerate(P)}
nx=[P[idx[p]+1]%10 for p in Q]
print('after 1:',{d:round(nx.count(d)/len(nx),3) for d in (1,3,7,9)})
import collections
w=collections.Counter()
lo=9*10**6
cnt=[sum(s[a:a+100]) for a in range(lo,N-100,100)]
m=sum(cnt)/len(cnt);v=sum((x-m)**2 for x in cnt)/len(cnt);print('windows of 100 near 1e7: mean',round(m,2),'var',round(v,2),'ratio',round(v/m,2))
