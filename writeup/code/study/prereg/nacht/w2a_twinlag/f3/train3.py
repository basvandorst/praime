import sys, math; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag/f3')
from model3 import *
mods=load3(sys.argv[1:])
Dmax=max(m[0] for m in mods)
for line in open('/home/bas/tien-experimenten/nacht/w2a_twinlag/f3/f3stats_9_15.txt'):
    L=line.split()
    if L[0]!='pair': continue
    a,b=int(L[1]),int(L[2]); M1,VA,VB,r=float(L[4]),float(L[6]),float(L[8]),float(L[10])
    if a<NMIN: continue
    sd=(1-r*r)/math.sqrt((3**(a-3)-1)/2)
    row=[]
    for T in [(b-1)/2, a/2, min((b-1)/2,a/2+1.5)]:
        if T>Dmax: row.append('   NA  '); continue
        row.append('%+.4f'%pred3(mods,a,b,T,M1,VA,VB))
    Tb=(b-1)/2
    alt='%+.4f'%pred3(mods,a,b,Tb,M1,VA,VB,'all') if Tb<=Dmax else 'NA'
    print('(%d,%d) meas %+.4f sd %.4f | even (b-1)/2,a/2,min: %s | all-chars (b-1)/2: %s'%(a,b,r,sd,' '.join(row),alt))
