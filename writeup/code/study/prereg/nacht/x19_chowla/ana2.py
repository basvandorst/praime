import sys, array
fn=sys.argv[1]; x=int(sys.argv[2])
a=array.array('q'); a.frombytes(open(fn,'rb').read())
n=x-1
R=a[0:n]; RL=a[n:2*n]; N2=a[2*n:3*n]
def rat(sel):
    s1=s2=s3=s4=0
    for i in sel:
        s1+=R[i]*R[i]; s2+=N2[i]; s3+=RL[i]*RL[i]; s4+=x-(i+1)
    return round(s1/s2,5), round(s3/s4,5), len(sel)
print('all',rat(range(n)))
for b in range(8):
    print('bin',b,rat(range(int(b*x/8),int((b+1)*x/8)-1 if b==7 else int((b+1)*x/8))))
for mod in [2,3,4,8,9,5,25,6,30]:
    out=[]
    for c in range(mod):
        out.append((c,)+rat(range(c-1 if c>0 else mod-1,n,mod)))
    print('mod',mod,out)
