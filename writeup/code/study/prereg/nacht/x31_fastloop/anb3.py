import sys, math
from anb import load, diff
TAB={}
for ln in open('s3_table.txt'):
    p=ln.split(); TAB[int(p[1])]=(float(p[3]),float(p[5]))
def meanlog2(A0,W):
    F=lambda t: t*(math.log(t)**2-2*math.log(t)+2) if t>0 else 0.0
    return (F(A0+W)-F(max(A0,1)))/W
def m3(w,h):
    cnt=w['cnt']; s1,s2,s3,s4=w['H'][h]; a1=s1/cnt; a2=s2/cnt; a3=s3/cnt
    m3c=a3-3*a1*a2+2*a1**3; var=a2-a1*a1
    U,T=TAB[h]; Lb=w['sL2']/cnt; L2=meanlog2(w['A0'],cnt)
    pred=h*L2+6*Lb*T+6*U-3*h*h*Lb-6*h*T+2*h**3
    sd=math.sqrt(15*4*h/(3*cnt))*var**1.5   # Gaussian sliding-window estimate (same correlation factor as for V)
    return m3c/h,pred/h,sd/h,m3c/var**1.5,pred/var**1.5
if __name__=='__main__':
    HS=[50,100,200,500,1000,2000,4000]
    for fn in sys.argv[1:]:
        cps=load(fn); w=cps[-1]
        print("window A0=%d cnt=%d"%(w['A0'],w['cnt']))
        for h in HS:
            a,p,sd,sk,skp=m3(w,h)
            print("  h %5d  M3/h meas %+9.3f pred %+9.3f res %+8.3f sd %.3f z %+.2f | skew meas %+.5f pred %+.5f"%(h,a,p,a-p,sd,(a-p)/sd,sk,skp))
