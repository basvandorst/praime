from lib import *
import math,sys
def factor(h):
    fs=[];g=2
    while h>1 and (g.bit_length()-1)*2<=h.bit_length()-1:
        while pmod(h,g)==0:
            q=0;a=h;db=g.bit_length()
            while a and a.bit_length()>=db:
                s=a.bit_length()-db;q|=1<<s;a^=g<<s
            h=q;fs.append(bin(g)[2:])
        g+=1
    if h>1: fs.append(bin(h)[2:])
    return fs
for n in (18,19,20,21,22):
    C=load('C',n);S=load('S',n);M=1<<n
    z=sorted(((C[h]/math.sqrt(2*S[h]),h) for h in range(1,M)),key=lambda x:-abs(x[0]))
    tail4=sum(1 for v,_ in z if abs(v)>4); 
    exp4=(M-1)*2*0.5*math.erfc(4/math.sqrt(2))
    tail5=sum(1 for v,_ in z if abs(v)>5); exp5=(M-1)*math.erfc(5/math.sqrt(2))
    print(n,'|z|>4',tail4,'exp',round(exp4,1),'|z|>5',tail5,'exp',round(exp5,2))
    for v,h in z[:5]: print('   ',round(v,2),bin(h)[2:],factor(h))
