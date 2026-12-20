import subprocess,sys
def run(co,m):
    s=subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
    return s.count('+'),s.count('-')+s.count('I'),s.count('0')
k=int(sys.argv[1]); clist=[int(x,16) for x in sys.argv[2].split(',')]; ms=range(int(sys.argv[3]),int(sys.argv[4])+1)
for c in clist:
    co=['%x'%c]+['0']*(k-1)+['1']
    out=[]
    for m in ms:
        p,q,z=run(co,m); out.append('%d:%+d/%d'%(m,p-q,p+q))
    print('X^%d+%x'%(k,c),' '.join(out))
