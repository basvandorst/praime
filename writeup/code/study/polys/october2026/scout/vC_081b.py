import sys; sys.set_int_max_str_digits(0)
from mpmath import mp, mpf, log10, floor
mp.dps=60
found={233:138801,263:768301,353:108301,367:109301,373:193701,397:46301,409:41201,421:78701,431:62651,433:57801,457:1766101,461:119701,463:56801,467:174201,479:53651,491:33751,503:91201,509:104351,521:282076,523:59401,541:438501}
minmargin=1
for p,k in found.items():
    d=len(str(p)); m=10**d
    lo=log10(mpf(p)); hi=log10(mpf(p+1)); a=lo-floor(lo); b=hi-floor(hi)
    f=k*log10(mpf(p)); f-=floor(f)
    margin=min(f-a,b-f); minmargin=min(minmargin,margin)
    assert a<=f<b and pow(p,k,m)==p
print("all 21 pass 60-digit log check + exact modular tail check; min boundary margin:",minmargin)
for p in (491,397,433,479,463,523):
    k=found[p]; s=str(p**k)
    print(p,k,"digits",len(s),"head",s[:3],"tail",s[-3:],"OK" if s[:3]==str(p) and s[-3:]==str(p) else "FAIL")
