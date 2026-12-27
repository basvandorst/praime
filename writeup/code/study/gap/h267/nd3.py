"""Random-Y control on section 293 item 4: is the measured 1.0238/1.0231/1.0239 a property of
the floor, or of Y = 10^k (which is divisor-rich, and divisors sit in ND(Y,M) for EVERY M)?"""
import math, json
import numpy as np
def realised(Y):
    A=math.isqrt(Y); x=np.arange(1,A+1,dtype=np.int64); r=Y%x
    mn=np.minimum(r,x-r); div=mn==0
    t=x.astype(np.float64)/np.where(div,1,mn); t[div]=np.inf; ts=np.sort(t)
    Ms=np.arange(1,max(32,int(8*Y**0.25))+1,dtype=np.int64)
    cnt=len(ts)-np.searchsorted(ts,Ms.astype(np.float64),side="right")
    i=int(np.argmin(Ms+cnt))
    return float((Ms+cnt)[i])/(2*2**0.5*Y**0.25), int(np.count_nonzero(div)), int(Ms[i])
out={}
for k in (8,10,12):
    Y=10**k; rr,nd,ms=realised(Y); out["1e%d"%k]=dict(ratio=rr,ndiv=nd,Mstar=ms)
    print("Y=1e%-3d ratio %.4f  divisors<=A: %3d  M*=%d"%(k,rr,nd,ms))
# matched random controls, same magnitude, and a divisor-rich non-power control
for lab,Y in [("rand 1e8",143087261),("rand 1e10",17358429107),("rand 1e12",1340298573011),
              ("720720*139 (rich)",720720*139),("2^27 (rich)",2**27)]:
    rr,nd,ms=realised(Y); out[lab]=dict(Y=Y,ratio=rr,ndiv=nd,Mstar=ms)
    print("%-18s ratio %.4f  divisors<=A: %3d"%(lab,rr,nd))
json.dump(out,open("nd_control.json","w"),indent=1)
