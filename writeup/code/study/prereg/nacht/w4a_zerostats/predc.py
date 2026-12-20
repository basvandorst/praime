import sys
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
import hlc
for D in (11,12,13):
    k,nm,W=hlc.mean_Kc(D,D+4)
    print('D=%d composites %d primitive chars %d: '%(D,nm,W)+' '.join('%d:%.4f'%(i+1,x) for i,x in enumerate(k)))
