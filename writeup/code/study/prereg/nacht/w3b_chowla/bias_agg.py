import sys,math
from collections import defaultdict
PRE={0:None,1:0,2:1,3:1,4:0}
NAMES=['sigma','rho','tau','c3a','c3b']
def v(h,P):
    from lib import pmod
    k=0
    while k<2 and h and pmod(h,P)==0:
        q=0;a=h;db=P.bit_length()
        while a and a.bit_length()>=db:
            s=a.bit_length()-db;q|=1<<s;a^=P<<s
        h=q;k+=1
    return k
def agg(files,label):
    acc=defaultdict(lambda:[0]+[0.0]*8)
    for fn in files:
        n=int(fn.split('bias')[1].split('.')[0].split('_')[0])
        for line in open(fn):
            h,st,C,S,CL,btw,bfx,btwL,bfxL=map(int,map(float,line.split()))
            m=1.0; mL=1.0
            for g in range(5):
                if st>>g&1:
                    p=PRE[g]
                    if p is None: m+=1; mL+=1
                    else:
                        vv=v(h,2 if p==0 else 3); m+= 1.0 if vv==1 else 2/3; mL+=0.5
            key='+'.join(NAMES[g] for g in range(5) if st>>g&1)
            e=acc[key]; e[0]+=1
            e[1]+=C*C; e[2]+=(C-btw-bfx)**2; e[3]+=2*S*m
            e[4]+=CL*CL; e[5]+=(CL-btwL-bfxL)**2; e[6]+=2**(n+1)*mL
            e[7]+=(C-btw-bfx)/math.sqrt(2*S*m); e[8]+=(CL-btwL-bfxL)/math.sqrt(2**(n+1)*mL)
    for k,e in sorted(acc.items()):
        print(f'{label} {k:28s} K={e[0]} mu raw={e[1]/e[3]:.4f} corr={e[2]/e[3]:.4f} meanres={e[7]/e[0]:+.3f} | L raw={e[4]/e[6]:.4f} corr={e[5]/e[6]:.4f} meanres={e[8]/e[0]:+.3f}')
if __name__=='__main__':
    agg(sys.argv[2:],sys.argv[1])
