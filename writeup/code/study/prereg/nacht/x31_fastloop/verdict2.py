import sys
from anb import *
HS_EX=[50,100,200,500,1000,2000,4000]; HS_MS=[10000,30000,100000]; HS_K=[200,500,1000,2000,4000]
exc3=exc4=0; excm3=excm4=0; resK=[]
for fn in sys.argv[1:]:
    w=load(fn)[-1]
    print("window A0=%d cnt=%d meanlog %.5f psi-mean %.7f"%(w['A0'],w['cnt'],w['slog']/w['cnt'],w['sL']/w['cnt']))
    for h in HS_EX:
        o=stats(w,h); r=o['Vh']-o['predEX']; z=r/o['sdG']; exc3+=abs(z)>3; exc4+=abs(z)>4
        if h in HS_K: resK.append(r)
        print("  h %6d V/h %.4f EX %.4f res %+.4f z %+.2f (MS res %+.4f) rec-gate %+.1e"%(h,o['Vh'],o['predEX'],r,z,o['Vh']-o['predMS'],o['Vrec']-o['Vh']))
    for h in HS_MS:
        o=stats(w,h); r=o['Vh']-o['predMS']; z=r/o['sdG']; excm3+=abs(z)>3; excm4+=abs(z)>4
        print("  h %6d V/h %.4f MS %.4f res %+.4f z %+.2f"%(h,o['Vh'],o['predMS'],r,z))
mr=sum(resK)/len(resK); Khat=KMS-mr
print("P2a: exceed 3sd %d of %d, exceed 4sd %d -> %s"%(exc3,len(HS_EX)*(len(sys.argv)-1),exc4,"PASS" if exc3<=1 and exc4==0 else "FAIL"))
print("P2b: exceed 3sd %d of %d, exceed 4sd %d -> %s"%(excm3,len(HS_MS)*(len(sys.argv)-1),excm4,"PASS" if excm3<=1 and excm4==0 else "FAIL"))
print("P2c: Khat = %.4f vs gamma+log2pi = %.4f, diff %+.4f (bar 0.048) -> %s"%(Khat,KMS,Khat-KMS,"PASS" if abs(Khat-KMS)<0.048 else "FAIL"))
print("P2d: mean res_EX = %+.4f (bar 0.036) -> %s"%(mr,"PASS" if abs(mr)<0.036 else "FAIL"))
