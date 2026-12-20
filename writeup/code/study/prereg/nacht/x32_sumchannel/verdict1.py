import math
cal=[(1048576,3.081),(1482880,3.038),(2097152,3.012),(2965824,2.961),(4194304,2.982),(5931648,2.989),(8388608,3.041),(11863296,3.026),(16777216,2.876)]
hi=[(1.4e8,2.669),(1.8e8,2.751),(2.5e8,2.876),(3.2e8,2.613),(3.6e8,2.617),(4.0e8,2.415)]
x29=[(2.2e8,2.699),(2.8e8,2.729),(1.3e8,2.663),(1.7e8,2.744),(4.6e8,2.688)]
shift=0.4346*(1.8247-1.771)
A=5.908-shift
m=sum(c for _,c in cal)/len(cal)
sd=math.sqrt(sum((c-m)**2 for _,c in cal)/(len(cal)-1))
def chi(f,s): return sum(((c-f(x))/s)**2 for x,c in cal)
mlog=lambda x:A-0.1679*math.log(x)
mconst=lambda x:2.661-shift
mab2=lambda x:1.2085+27.69/math.log(x)-shift
print('cal mean %.3f sd %.3f n %d'%(m,sd,len(cal)))
for s in (sd,0.10):
    print('sigma %.3f: chi2 M_log %.1f  M_const %.1f  M_ab2 %.1f'%(s,chi(mlog,s),chi(mconst,s),chi(mab2,s)))
pts=[(math.log(x),c,sd) for x,c in cal]+[(math.log(x),c-shift,0.16) for x,c in hi]+[(math.log(x),c,0.16) for x,c in x29]
w=[1/s**2 for _,_,s in pts];sw=sum(w)
mx=sum(wi*p[0] for wi,p in zip(w,pts))/sw;my=sum(wi*p[1] for wi,p in zip(w,pts))/sw
sxx=sum(wi*(p[0]-mx)**2 for wi,p in zip(w,pts))
b=sum(wi*(p[0]-mx)*(p[1]-my) for wi,p in zip(w,pts))/sxx
print('free slope %.4f +- %.4f  intercept at mean %.3f (ln x %.2f)  theory -0.1679, half -0.0839'%(b,1/math.sqrt(sxx),my,mx))
