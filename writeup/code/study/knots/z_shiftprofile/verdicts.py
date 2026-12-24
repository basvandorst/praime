import numpy as np
b=np.loadtxt('B_full_prof6.txt'); lo,hi=b[:,0],b[:,1]
V1,V1se,V3,V3se=b[:,2],b[:,3],b[:,10],b[:,11]; DV,DVse=b[:,18],b[:,19]; D1,D2,Dt=b[:,20],b[:,22],b[:,24]
print('band      V1        V3        DV         Ddet1   Ddet   pullA(1.44) pullA\'(0.75) sign')
res={}
for f,key in ((1.44,'A'),(0.75,"A'")):
    m=np.abs(D1)>0.02; pull=(DV-f*D1)/np.sqrt(DVse**2+(0.25*f*D1)**2); res[key]=((np.abs(pull[m])<2).sum(),m.sum()); res[key+'pull']=pull
for i in range(len(lo)):
    print('%.2f-%.2f %+.3f±%.3f %+.3f±%.3f %+.3f±%.3f %+.3f %+.3f  %+.2f %+.2f %s'%(lo[i],hi[i],V1[i],V1se[i],V3[i],V3se[i],DV[i],DVse[i],D1[i],Dt[i],res['Apull'][i],res["A'pull"][i],'ok' if np.sign(DV[i])==np.sign(Dt[i]) else 'X'))
print('(A) 1.44: within 2 s.e.+25%%: %d/%d'%res['A']); print("(A') 0.75: %d/%d"%res["A'"])
m=np.abs(D1)>0.02; c=(DV[m]*D1[m]/DVse[m]**2).sum()/((D1[m]**2)/DVse[m]**2).sum(); print("(A') WLS factor on fresh cell: %.2f (clause [0.5,1.1])"%c)
m=np.abs(Dt)>0.02; ag=(np.sign(DV[m])==np.sign(Dt[m])); print('(B) sign agreement all: %d/%d = %.2f'%(ag.sum(),m.sum(),ag.mean())); m2=m&(lo>=0.7); ag2=(np.sign(DV[m2])==np.sign(Dt[m2])); print("(B') r>=0.7: %d/%d = %.2f"%(ag2.sum(),m2.sum(),ag2.mean()))
i=np.nonzero((lo>=0.5)&(lo<0.6))[0]; d=DV[i].mean(); se=np.sqrt((DVse[i]**2).sum())/2; print("(B'') DV on [0.5,0.63): %+.3f ± %.3f (%.1f s.e.), Ddet %+.3f"%(d,se,d/se,Dt[i].mean()))
def band(lo_,hi_,arr,se): i=np.nonzero((lo>=lo_-1e-3)&(hi<=hi_+1e-3))[0]; return arr[i].mean(), np.sqrt((se[i]**2).sum())/len(i)
def excess(a,se,feat,nb):
    f,fs=band(*feat,a,se); n=[band(*x,a,se) for x in nb]; nm=np.mean([x[0] for x in n]); ns=np.sqrt(sum(x[1]**2 for x in n))/len(n); return f-nm, np.sqrt(fs**2+ns**2)
e,s=excess(V3,V3se,(6.35,8.0),[(5.657,6.35),(8.0,8.98)]); print('(C) V3 b=7 excess %+.3f ± %.3f (%.1f s.e.; need >= 0.04 at 2 s.e.)'%(e,s,e/s))
e,s=excess(V1,V1se,(6.35,8.0),[(5.657,6.35),(8.0,8.98)]); print('(C) V1 b=7 excess %+.3f ± %.3f (need |.| < 0.04+2se)'%(e,s))
e,s=excess(V1,V1se,(8.0,8.98),[(7.127,8.0)]); print('(C) V1 b=9 excess %+.3f ± %.3f (clause [-0.06,0.10])'%(e,s))
e,s=excess(V1,V1se,(2.52,3.564),[(2.0,2.52),(3.564,4.0)]); print('(C) V1 b=3 excess %+.3f ± %.3f (need no excess beyond 0.04+2se)'%(e,s))
e,s=excess(V3,V3se,(2.52,3.564),[(2.0,2.52),(3.564,4.0)]); print('    V3 b=3 excess %+.3f ± %.3f'%(e,s))
e,s=excess(V1,V1se,(4.49,5.657),[(3.564,4.49),(5.657,6.35)]); print('    V1 b=5 excess %+.3f ± %.3f'%(e,s))
e,s=excess(V1,V1se,(0.891,1.1225),[(0.707,0.891),(1.1225,1.414)]); print('    V1 b=1 excess %+.3f ± %.3f'%(e,s))
# (D) from the 1/12 profile
p=np.loadtxt('B_full_prof12.txt'); plo,phi=p[:,0],p[:,1]; pV1,pse=p[:,2],p[:,3]
def pb(a,b_): i=np.nonzero((plo>=a-1e-3)&(phi<=b_+1e-3))[0]; return pV1[i].mean(), np.sqrt((pse[i]**2).sum())/len(i), i
f,fs,_=pb(4.45,5.29); n1,n1s,_=pb(3.96,4.45); n2,n2s,_=pb(5.61,6.30); e=f-(n1+n2)/2; s=np.sqrt(fs**2+(n1s**2+n2s**2)/4); print('(D) b=5 onset/end: on-bins [4.45,5.29) mean %+.3f, off-bins %+.3f/%+.3f: excess %+.3f ± %.3f (%.1f s.e.)'%(f,n1,n2,e,s,e/s))
for a in (3.96,4.20,4.45,4.71,4.99,5.29,5.61,5.95):
    i=np.nonzero(np.abs(plo-a)<0.02)[0]; print('   bin %.2f-%.2f V1 %+.3f ± %.3f'%(plo[i[0]],phi[i[0]],pV1[i[0]],pse[i[0]]))
print('refutation: peak DV %+.3f ± %.3f vs 0.5 x Ddet1 = %.3f; b=5 DV %+.3f'%(DV[11:13].mean(),np.sqrt((DVse[11:13]**2).sum())/2,0.5*D1[11:13].mean(),DV[25:27].mean()))
