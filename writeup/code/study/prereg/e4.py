import math,random,subprocess,sys
R=[l.split() for l in open('classno.tsv')]
R=[(int(d),int(h),float(L)) for d,h,L,n in R]
C=[r for r in R if (-r[0])%8==3 and -r[0]>3]   # d = 5 mod 8 -> A=(1-d)/4 odd, 2 inert
C.sort(key=lambda r:r[2])
random.seed(12345)
sel=[('small',r) for r in C[:20]]+[('large',r) for r in C[-20:]]+[('random',r) for r in random.sample(C[20:-20],20)]
sel.append(('euler',[r for r in R if r[0]==-163][0]))
# primes to 1e6
M=10**6; s=bytearray([1])*(M+1); s[0]=s[1]=0
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
P=[p for p in range(3,M+1) if s[p]]
def chi(d,p):
    r=d%p
    if r==0: return 0
    return 1 if pow(r,(p-1)//2,p)==1 else -1
As=[(1-r[0])//4 for _,r in sel]
out=subprocess.run(['./e4','200000'],input='\n'.join(map(str,As)),capture_output=True,text=True).stdout.split('\n')
res={int(l.split()[0]):(int(l.split()[1]),float(l.split()[2])) for l in out if l}
allpass=True; zs=[]
print("group   d          h    L(1,chi)  C_from_h   count   pred     ratio   z")
for g,(d,h,L) in sel:
    lk=0.0
    for p in P:
        c=chi(d,p); lk+=math.log1p(-c/((p-1)*(p-c)))
    Cbh=(4/3)*math.exp(lk)/L
    A=(1-d)//4; cnt,li=res[A]; pred=Cbh*li; ratio=cnt/pred; z=(cnt-pred)/math.sqrt(pred)
    zs.append(z); ok=abs(ratio-1)<=0.03
    if g!='euler' and not ok: allpass=False
    print("%-7s %-10d %-4d %.4f   %.4f   %6d %8.1f  %.4f %+.2f %s"%(g,d,h,L,Cbh,cnt,pred,ratio,z,'' if ok else '<-- outside 3%'))
print("PASS(3%% rule, 60 polys):",allpass)
zz=zs[:60]; print("z-scores: mean %.3f, sd %.3f, max|z| %.2f"%(sum(zz)/60, (sum(x*x for x in zz)/60-(sum(zz)/60)**2)**.5, max(abs(x) for x in zz)))
