import math
from ana34 import *
XS=[70000000,100000000]
NM=('B1','B2','B3','B4','tot')
LAW={'B1':(4.740,1.121,-0.1322),'B2':(4.164,0.010,-0.0539),'B3':(3.274,0.552,-0.0717),'B4':(2.201,-0.013,-0.0168),'tot':(3.571,0.409,-0.0677)}
out=[]
def P(s):
    print(s);out.append(s)
acc={nm:[0,0,0] for nm in NM}
for x in XS:
    rows,g=ana29.perbin(x,f'c5/e{x}.txt',f'c5/l{x}.txt',f'c5/hl{x}.txt',False)
    line='x=%d ln x %.3f'%(x,math.log(x))
    for nm,(a,b) in zip(NM,BANDS+[(0,32)]):
        q=ana29.agg(rows,a,b);h=hl_c(2310,a,b)
        craw=(q['E2']-q['d']-q['t3']-q['t4'])/q['w1'];r=q['cnl']-h
        K,A,B=LAW[nm];law=K+A+B*math.log(x)
        acc[nm][0]+=craw/2;acc[nm][1]+=law/2;acc[nm][2]+=r/2
        line+=' | %s c %.3f law %.3f r %+.3f'%(nm,craw,law,r)
    P(line)
P('mean of the two x: c measured %s'%' '.join('%.3f'%acc[nm][0] for nm in NM))
P('                   c law      %s'%' '.join('%.3f'%acc[nm][1] for nm in NM))
P('                   r measured %s'%' '.join('%+.3f'%acc[nm][2] for nm in NM))
a=abs(acc['tot'][0]-acc['tot'][1])<=0.125
b=all(abs(acc[nm][0]-acc[nm][1])<=0.30 for nm in NM[:4])
c=-0.96<=acc['tot'][2]<=-0.70
P('P5a |c_tot - law| = %.3f <= 0.125: %s'%(abs(acc['tot'][0]-acc['tot'][1]),'PASS' if a else 'FAIL'))
P('P5b band deviations %s, all <= 0.30: %s'%(' '.join('%+.3f'%(acc[nm][0]-acc[nm][1]) for nm in NM[:4]),'PASS' if b else 'FAIL'))
P('P5c r_tot %+.3f in [-0.96, -0.70]: %s'%(acc['tot'][2],'PASS' if c else 'FAIL'))
P('OVERALL '+('PASS' if a and b and c else 'FAIL'))
open('verdict_x34_5.txt','w').write('\n'.join(out)+'\n')
