import math
gam=0.57721566490153286061; lim=2+gam-math.log(4*math.pi)
pp=[]
for n in range(2,2001):
    m=n;p=None
    for q in range(2,int(n**0.5)+1):
        if m%q==0:p=q;break
    p=p or n
    while m%p==0:m//=p
    if m==1:pp.append((n,math.log(p)))
worst=0;arg=None
for i in range(1,200001):
    y=1+i*0.01
    if y>2000:break
    g=sum(L*(y/n-1) for n,L in pp if n<=y)-y*math.log(y)+(1+gam)*y
    d=abs(g-math.log(2*math.pi)+sum(y**(-2*k)/(2*k*(2*k+1)) for k in range(1,30)))/math.sqrt(y)
    if d>worst:worst,arg=d,y
print(f"with the trivial-zero term, max over 1<y<=2000 (step 0.01): {worst:.5f} at y={arg:.2f}; bound {lim:.5f}")
