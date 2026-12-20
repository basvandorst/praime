import sys
from anb import load, stats
from anb3 import m3
HS=[50,100,200,500,1000]; e3=e4=0; rel={h:[] for h in HS}; nt=0
for fn in sys.argv[1:]:
    w=load(fn)[-1]; print("window A0=%d cnt=%d"%(w['A0'],w['cnt']))
    for h in HS:
        a,p,sd,sk,skp=m3(w,h); z=(a-p)/sd; e3+=abs(z)>3; e4+=abs(z)>4; nt+=1; rel[h].append((a-p)/p)
        o=stats(w,h)
        print("  h %5d M3/h meas %+9.3f pred %+9.3f z %+.2f rel %+.4f | skew %+.5f pred %+.5f | V/h-EX %+.4f"%(h,a,p,z,(a-p)/p,sk,skp,o['Vh']-o['predEX']))
print("P4a: exceed 3sd %d of %d, exceed 4sd %d -> %s"%(e3,nt,e4,"PASS" if e3<=1 and e4==0 else "FAIL"))
ok=True
for h,bar in ((50,0.02),(100,0.02),(200,0.04)):
    m=sum(rel[h])/len(rel[h]); ok&=abs(m)<bar; print("P4b: h %d mean rel dev %+.4f (bar %.2f) %s"%(h,m,bar,"ok" if abs(m)<bar else "FAIL"))
print("P4b ->","PASS" if ok else "FAIL")
