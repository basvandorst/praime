import subprocess,itertools,sys
def run(co,m):
    s=subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
    p=s.count('+');q=s.count('-')
    return p,q
def show(name,co,k,Nmax=28):
    out=[]
    for m in range(2,Nmax//k+1):
        p,q=run(co,m)
        if p+q==0: out.append('.')
        elif q==0: out.append('+')
        elif p==0: out.append('-')
        else: out.append('%.2f'%((p-q)/(p+q)))
    return out
fams=[]
for k in range(2,9):
    for c in range(1,16):
        co=['%x'%c]+['0']*(k-1)+['1']
        fams.append(('X^%d+c%x'%(k,c),co,k))
for k in range(3,9):
    for j in range(1,k):
        for c in [2,3,7,0xb]:
            co=['%x'%c]+['0']*(k-1)+['1']; co[j]='1'
            fams.append(('X^%d+X^%d+c%x'%(k,j,c),co,k))
            co=['%x'%c]+['0']*(k-1)+['1']; co[j]='2'
            fams.append(('X^%d+tX^%d+c%x'%(k,j,c),co,k))
for name,co,k in fams:
    o=show(name,co,k)
    forced=all(x in '+-.' for x in o[1:])
    print(('FORCED ' if forced else '       ')+name,' '.join(o))
