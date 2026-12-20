import math
from verdict3 import rd
XS=[600000,850000]
out=[]
def P(s):
    print(s);out.append(s)
dl=[];rt=[];ratio=[];rc=[[],[],[],[]]
for x in XS:
    r,craw,W1,tot,chk=rd(f'c4/t{x}.txt',f'c4/hl{x}.txt')
    wa=W1[0]+W1[1];wb=W1[2]+W1[3]
    ra=(r[0]*W1[0]+r[1]*W1[1])/wa;rb=(r[2]*W1[2]+r[3]*W1[3])/wb
    rtot=(ra*wa+rb*wb)/(wa+wb)
    dl.append(ra-rb);rt.append(rtot);ratio.append(rb/ra)
    for c in range(4):rc[c].append(r[c])
    P('x=%d c_raw %.3f r_tot %+.3f | r by class (none, 5|h, 3|h, 15|h): %s | c_raw by class %s | r(3 not| h) %+.3f r(3|h) %+.3f Delta %+.3f ratio %.3f'%(x,tot,rtot,' '.join('%+.3f'%r[c] for c in range(4)),' '.join('%.3f'%craw[c] for c in range(4)),ra,rb,ra-rb,rb/ra))
md=sum(dl)/2;mr=sum(rt)/2;mq=sum(ratio)/2
a=-0.65<=md<=-0.30;b=0.20<=mq<=0.50;c=-0.50<=mr<=-0.30
P('P4a mean Delta %+.3f in [-0.65, -0.30]: %s'%(md,'PASS' if a else 'FAIL'))
P('P4b mean ratio r(3|h)/r(3 not| h) %.3f in [0.20, 0.50]: %s'%(mq,'PASS' if b else 'FAIL'))
P('P4c mean r_tot %+.3f in [-0.50, -0.30]: %s'%(mr,'PASS' if c else 'FAIL'))
P('OVERALL '+('PASS' if a and b and c else 'FAIL'))
open('verdict_x34_4.txt','w').write('\n'.join(out)+'\n')
