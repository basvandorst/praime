import math
# I_m = |sum_{X<x<=2X} e(m Y/x)| with the phase from the exact residue, integers only
for Y in (10**12, 10**14):
    X=math.isqrt(Y)
    for m in (1,):
        sr=si=0.0
        for x in range(X+1, 2*X+1):
            t=(m*Y)%x/x
            a=2*math.pi*t
            sr+=math.cos(a); si+=math.sin(a)
        print("Y=1e%-2d m=%d  I_m/Y^(1/4) = %.5f" % (len(str(Y))-1, m, math.hypot(sr,si)/Y**0.25))
