import math,cmath,json,os
exec(open('zdiag.py').read().split("if __name__")[0])
S1=sum(2/(0.25+g*g) for g in Z)+2*(math.log(gm/(2*math.pi))+1)/(math.pi*gm)
TAB='gtab.json'
if os.path.exists(TAB):
    us,gs=json.load(open(TAB))
else:
    us=[10**(-5+9*i/720) for i in range(721)];gs=[Gd(u) for u in us]
    json.dump([us,gs],open(TAB,'w'))
lus=[math.log(u) for u in us]
def Gi(u):
    if u<=us[0]:return gs[0]*u/us[0]
    if u>=us[-1]:return S1*(1+u)
    x=math.log(u);i=int((x-lus[0])/(lus[1]-lus[0]));i=min(max(i,0),len(us)-2)
    f=(x-lus[i])/(lus[i+1]-lus[i]);return gs[i]*(1-f)+gs[i+1]*f
def xlogx(s):return s*math.log(s) if s>0 else 0.0
def J(t,H):
    return (xlogx(t+H)-(t+H))-(xlogx(t)-t)-(xlogx(H)-H) if H>0 else 0.0
def V(t,H):
    if H<=0:return 0.0
    if t<=0:return S1*H
    return t*Gi(H/t)
def W_zero(a,c,withV=True,withB=True):
    a,c=min(a,c),max(a,c);H=c-a
    if H<=0:return 0.0
    return (0.5*V(a,H) if withV else 0)+(b*H if withB else 0)-0.5*J(a,H)
def I(th,W):
    w=1-th;h=th
    return 2*W(0,w)+2*W(h,1)+2*(W(0,1)-W(0,h)-W(w,1)+W(min(h,w),max(h,w)))
def cval(W,n=20000):
    return sum(I((j+0.5)/n,W) for j in range(n))/n
if __name__=='__main__':
    print('S1=sum 1/|rho|^2',S1,'2+gamma-log4pi',2+G_-math.log(4*math.pi))
    print('c full (zeros diag + b - J/2):',cval(W_zero))
    Vonly=lambda a,c: 0.5*V(min(a,c),abs(c-a))
    print('c from V/2 alone',cval(Vonly))
    print('c from b H - J/2 alone (no zeros)',cval(lambda a,c:W_zero(a,c,False)))
