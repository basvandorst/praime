import math
for Y in (10**8,10**10,10**12):
    A=math.isqrt(Y)
    f=[Y//x for x in range(1,A+1)]
    runs=0;i=0;n=len(f)
    while i<n:
        runs+=1
        if i+1>=n: break
        d=f[i+1]-f[i]; j=i+1
        while j+1<n and f[j+1]-f[j]==d: j+=1
        i=j+1
    s=0.0
    for x in range(1,A+1):
        v=Y/(x*x); s+=abs(v-round(v))
    print("Y=1e%-2d K1=%d  sum||g||=%.1f  ratio=%.4f  K1/sqrtY=%.4f"%(len(str(Y))-1,runs,s,runs/s,runs/A))
