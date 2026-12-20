import sys,subprocess
def pmod(a,b):
    db=b.bit_length()
    while a and a.bit_length()>=db: a^=b<<(a.bit_length()-db)
    return a
def mu_direct(f):
    r=0; g=2
    while f>1 and g.bit_length()*2-2<=f.bit_length()-1+0:
        if pmod(f,g)==0:
            f2=f
            cnt=0
            while pmod(f2,g)==0:
                # divide
                q=0;a=f2;db=g.bit_length()
                while a and a.bit_length()>=db:
                    s=a.bit_length()-db; q|=1<<s; a^=g<<s
                f2=q; cnt+=1
            if cnt>1: return 0
            r+=1; f=f2
        g+=1
    if f>1: r+=1
    return -1 if r%2 else 1
bad=0
for n in range(1,15):
    subprocess.run(['./chow',str(n),'mu','mu_tmp.bin'],check=True,capture_output=True)
    d=open('mu_tmp.bin','rb').read()
    for low in range(1<<n):
        m=d[low]; m=m-256 if m>127 else m
        if m!=mu_direct((1<<n)|low): bad+=1
    print(n,'checked',1<<n,'bad',bad)
import os; os.remove('mu_tmp.bin')
