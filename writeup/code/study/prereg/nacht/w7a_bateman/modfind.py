import subprocess,sys
from feat import split,name,factor,deg,pmod
def dump(co,m):
    return subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
def findM(co,ms,maxd=4):
    data=[(m,dump(co,m)) for m in ms]
    for d in range(0,maxd+1):
        for M in range(1<<d,2<<d):
            ok=True
            for m,s in data:
                tab={}
                for low in range(1<<m):
                    e=s[low]
                    if e=='0': continue
                    h=(1<<m)|low; r=pmod(h,M) if d>0 else 0
                    v=(e=='+')^(m&1)
                    if tab.setdefault(r,v)!=v: ok=False;break
                if not ok: break
            if ok: return M
    return None
if __name__=='__main__':
    k=int(sys.argv[1])
    for c in [int(x,16) for x in sys.argv[2].split(',')]:
        co=['%x'%c]+['0']*(k-1)+['1']
        a,b=split(c)
        M=findM(co,[6,7] if k==4 else [int(x) for x in sys.argv[3].split(',')])
        print('%x a=%s b=%s M=%s'%(c,name(a),name(b),name(M) if M else None))
