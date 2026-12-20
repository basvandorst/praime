from lib import *
import math
for n in range(16,23):
    C=load('C',n);S=load('S',n);M=1<<n
    for lo in (0, n//2+2):
        cnt=0;tot=0;cnt3=0
        for h in range(1<<lo if lo else 1,M):
            z=C[h]/math.sqrt(2*S[h]); tot+=1
            if abs(z)>4: cnt+=1
            if abs(z)>3: cnt3+=1
        e4=tot*math.erfc(4/math.sqrt(2)); e3=tot*math.erfc(3/math.sqrt(2))
        print(n,'deg>=',lo,'|z|>4',cnt,round(cnt/e4,3),'|z|>3',cnt3,round(cnt3/e3,3))
