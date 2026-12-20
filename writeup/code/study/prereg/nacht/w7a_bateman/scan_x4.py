import subprocess,sys
def run(co,m):
    s=subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
    return s.count('+'),s.count('-')+s.count('I')
k=int(sys.argv[1]); ms=[int(x) for x in sys.argv[2].split(',')]; dmax=int(sys.argv[3])
for c in range(2,1<<(dmax+1)):
    co=['%x'%c]+['0']*(k-1)+['1']
    row=[]
    for m in ms:
        p,q=run(co,m)
        row.append('.' if p+q==0 else '+' if q==0 else '-' if p==0 else 'x')
    print('%x'%c, bin(c)[2:], ''.join(row))
