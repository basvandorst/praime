import sys, numpy as np
f=sys.argv[1]; tag=sys.argv[2]; d=np.load(f)
for k in ('S','P','SG','Ng','Q'): np.save('%s_%s.npy'%(tag,k),d[k])
np.save('%s_meta.npy'%tag,np.array([float(d['xc']),int(d['N']),int(d['NMAX'])]))
print(tag,'converted')
