import subprocess
def dump(co,m): return subprocess.run(['nice','-n','10','./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
for A in range(2,8):
    for c in range(1,16):
        co=['%x'%c,'0','0','0','%x'%A]; row=[]
        for m in (5,6,7):
            s=dump(co,m); p=s.count('+')+s.count('J'); q=s.count('-')+s.count('I')
            if p+q==0: row.append('.')
            elif q==0: row.append('+' if m%2==0 else '-')
            elif p==0: row.append('-' if m%2==0 else '+')
            else: row.append('x')
        print('A=%x c=%x'%(A,c),''.join(row))
