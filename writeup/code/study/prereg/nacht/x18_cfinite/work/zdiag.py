import math,cmath
G_=0.5772156649015329;b=(G_+math.log(2*math.pi))/2
Z=[float(l) for l in open('/home/bas/tien-experimenten/nacht/x15_denoise/dl/zeros1')]
gm=Z[-1]
def Gd(u):
    a=math.log1p(u);s=0.0;m=math.sqrt(1+u)
    for g in Z:
        z=m*cmath.exp(1j*g*a)-1
        s+=abs(z)**2/(0.25+g*g)
    s*=2
    s+=(2+u)*(math.log(gm/(2*math.pi))+1)/(math.pi*gm)
    return s
def Jt(u):
    return (1+u)*math.log(1+u)-(1+u)+1-(u*math.log(u)-u) if u>0 else 0.0
if __name__=='__main__':
    print('sum 1/|rho|^2 check', Gd(1e9)/(1+1e9) if False else '')
    for u in [0.001,0.003,0.01,0.03,0.1,0.2,0.3,0.5,1,2,5]:
        g=Gd(u);j=Jt(u)
        print(f"u={u:7.3f} Vdiag/H={g/u:9.4f}  (J-2bH)/H={(j-2*b*u)/u:9.4f}  W/H={(0.5*(g-j)+b*u)/u:8.4f}  log(1/u)={math.log(1/u):7.3f}")
