import sys
f=sys.argv[1]; x=int(sys.argv[2])
H=[];R=[];N2=[];RL=[]
for l in open(f):
    a=l.split(); H.append(int(a[0]));R.append(int(a[1]));N2.append(int(a[2]));RL.append(int(a[3]))
def rat(sel):
    a=sum(R[i]**2 for i in sel); b=sum(N2[i] for i in sel)
    c=sum(RL[i]**2 for i in sel); d=sum(x-H[i] for i in sel)
    return a/b, c/d, len(sel)
idx=range(len(H))
print('all',rat(idx))
for b in range(8):
    print('bin',b,rat([i for i in idx if b*x/8<=H[i]<(b+1)*x/8]))
for mod in [2,3,4,8,9]:
    for c in range(mod):
        print('mod',mod,c,rat([i for i in idx if H[i]%mod==c]))
top=sorted(idx,key=lambda i:-R[i]**2/max(N2[i],1))[:8]
print([(H[i],R[i],N2[i]) for i in top])
top=sorted(idx,key=lambda i:-R[i]**2)[:8]
print([(H[i],R[i],N2[i]) for i in top])
