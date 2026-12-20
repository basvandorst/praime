import math
from ana34 import *
XS=[70000000,100000000]
out=[];es=[]
for x in XS:
    rows,g=ana29.perbin(x,f'c5/e{x}.txt',f'c5/l{x}.txt',f'c5/hl{x}.txt',False)
    q=ana29.agg(rows,0,32);r=q['cnl']-hl_c(2310,0,32);e=-100*r*q['w1']/q['d'];es.append(e)
    out.append('x=%d r %+.3f W1/D %.5f eps %.3f percent'%(x,r,q['w1']/q['d'],e))
m=sum(es)/2
out.append('P6 mean eps %.3f percent in [1.18, 1.58]: %s'%(m,'PASS' if 1.18<=m<=1.58 else 'FAIL'))
print('\n'.join(out));open('verdict_x34_6.txt','w').write('\n'.join(out)+'\n')
