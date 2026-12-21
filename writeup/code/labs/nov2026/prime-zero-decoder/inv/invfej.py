import numpy as np,sys,time
from scipy.special import sici
from scipy.optimize import least_squares
import inv3
from inv3 import NN,LL,theta,Z
S=inv3.S
def tabs(beta):
    if beta==0:
        ss=np.where(np.abs(S)<1e-9,1e-9,S);K1=(1-np.cos(ss))/(np.pi*ss*ss);KC=0.5+(np.sign(S)*sici(np.abs(ss))[0]-(1-np.cos(ss))/ss)/np.pi
        return K1,KC
mode=sys.argv[1]
if mode=='fejer':
    K1,KC=tabs(0);inv3.K1[:]=K1;inv3.KC[:]=KC;inv3.wfun.__globals__['A']=0
    import inv3 as m
    m.wfun=lambda u:1-u
    m.NX.__globals__['wfun']=m.wfun
for X in [30,100,300]:
    out='%s X=%-4d'%(mode,X)
    for r in [2.5,2.0,1.6,1.3]:
        T=2*np.pi*(X/r)**2
        e0,e1,cnt,res=inv3.run(T,X);out+='  ratio %.1f: max %.1e'%(r,e1.max())
    print(out,flush=True)
