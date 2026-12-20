import cmath, math
M=0b10011
def mulmod(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
        if a&16:a^=M
    return r
def pm(a,m):
    dm=m.bit_length()-1
    while a and a.bit_length()-1>=dm: a^=m<<(a.bit_length()-1-dm)
    return a
LOG={};x=1
for i in range(15): LOG[x]=i; x=mulmod(x,2)
Lc={}
for j in range(15):
    c=[0j]*4
    for k in range(4):
        for F in range(1<<k,2<<k):
            r=pm(F,M)
            if r: c[k]+=cmath.exp(2j*math.pi*j*LOG[r]/15)
    Lc[j]=c
def psi(m,j):
    j%=15
    if j==0: return 2**m-(4 if m%4==0 else 0)
    c=Lc[j]; p=[0]*(m+1)
    for t in range(1,m+1):
        s=-t*c[t] if t<=3 else 0
        for i in range(1,min(t,4)):
            s-=c[i]*p[t-i]
        p[t]=s
    return -p[m]
def Phi(m,k): return 2*psi(m,k).imag-2*psi(m,2*k).imag-psi(m,5*k).imag if True else 0
for k in range(15):
    row=[]
    for m in range(1,31):
        v=Phi(m,k) if k%15 else 0
        row.append('0' if abs(v)<1e-6*2**(m/2) else 'x')
    print("k=%2d"%k,''.join(row))
