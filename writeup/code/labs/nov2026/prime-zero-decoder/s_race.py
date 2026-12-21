import numpy as np, math
from harness import PR
Z=np.loadtxt("zeros_chi4.txt")
chi=lambda m:(0,1,0,-1)[m%4]
def psi_chi(x):
    s=0.0
    for p in PR:
        p=int(p)
        if p>x: break
        q=p
        while q<=x: s+=chi(q)*math.log(p); q*=p
    return s
def formula(x,T,c):
    g=Z[Z<=T]; L=math.log(x)
    return -2*math.sqrt(x)*((0.5*np.cos(g*L)+g*np.sin(g*L))/(0.25+g*g)).sum()-c+math.atanh(1/x)
for c,name in ((0.7831887854,"L'/L(0) = 0.78319"),(0.0,"no constant"),(-0.7831887854,"minus")):
    print(name,[round(psi_chi(x)-formula(x,3300,c),3) for x in (50.5,200.5,1000.5,5000.5,20000.5)])
print("true values:",[round(psi_chi(x),3) for x in (50.5,200.5,1000.5,5000.5,20000.5)])
