import sys,math,re
ev=open(sys.argv[1]).read().splitlines(); sc=open(sys.argv[2]).read().splitlines(); ns=list(map(int,sys.argv[3].split(',')))
M1={};T1={};VK={}
for l in ev:
    t=l.split()
    if 'M1' in t:
        n=int(t[0][2:]); M1[n]=float(t[2][5:]); T1[n]=(int(t[4][7:]),float(t[5][5:]))
    if 'VK' in t:
        n=int(t[0][2:]); VK[n]=list(map(int,t[2:]))
for n in ns:
    b=math.sqrt(2*n*math.log(2))+1
    k=n//2+1
    print(f'n={n} M1 zmax={M1[n]:.3f} bound={b:.3f} {"PASS" if M1[n]<=b else "FAIL"} | LowDeg V(n,{k})/2^(n-1)={VK[n][k]/2**(n-1):.4f} {"PASS" if VK[n][k]>2**(n-1) else "FAIL"}')
c=sum(T1[n][0] for n in ns); e=sum(T1[n][1] for n in ns)
print(f'T1 pooled count4={c} exp={e:.1f} ratio={c/e:.4f} {"PASS" if 1.1<=c/e<=1.6 else "FAIL"}')
acc={'sigma':[0,0],'rho':[0,0]}; sq=[0,0]
for l in sc:
    t=l.split(); n=int(t[0][2:])
    if n not in ns: continue
    if t[1]=='S1':
        cl=t[2][6:]; K=int(t[3][2:]); z2=float(t[4][7:]); m=float(t[5][6:])
        if cl in acc: acc[cl][0]+=K*z2; acc[cl][1]+=K*m
    if t[1]=='S2':
        K=int(t[3][2:]); z2=float(t[4][7:]); sq[0]+=K*z2; sq[1]+=K
for cl,v in acc.items():
    r=v[0]/v[1]; print(f'S1 {cl}-only pooled ratio meanz2/meanm={r:.4f} {"PASS" if 1.05<=r<=1.45 else "FAIL"}')
r=sq[0]/sq[1]; print(f'S2 squares pooled meanz2={r:.4f} {"PASS" if 1.03<=r<=1.35 else "FAIL"}')
