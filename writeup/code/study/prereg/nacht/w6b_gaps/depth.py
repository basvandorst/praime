import sys, math
def dep(f):
    T={}
    for l in open(f):
        a=l.split()
        if a and a[0]=='depth': T[int(a[1])]=[float(x) for x in a[2:]]
    return T
def deepfrac(T,c,lift):
    row=T[c]; tot=sum(row)
    if tot==0: return 0,0
    L=int(math.log2(max(c,1)*NN))+lift
    return sum(row[L:])/tot, tot
NN=int(sys.argv[1])
fs=sys.argv[2:]
Ts=[dep(f) for f in fs]
for c in range(2,16):
    print(c, ' '.join('%s %.4f(%d)'%(f.split('_')[-1][:5],*deepfrac(T,c,2)) for f,T in zip(fs,Ts)))
