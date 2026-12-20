import sys,os
import verdict1 as v
f=open('verdict_x35_1x.txt','w')
class Tee:
    def write(self,s):sys.stdout.write(s);f.write(s)
tee=Tee()
for x,z,exact in ((262144,31,True),(4194304,31,False),(8388608,7621,False)):
    if os.path.isdir(f'c1/r_{x}_{z}') and len(os.listdir(f'c1/r_{x}_{z}'))>=300:
        v.analyse(x,z,exact,out=tee)
    else:
        print('x=%d z=%d: not run / incomplete'%(x,z),file=tee)
