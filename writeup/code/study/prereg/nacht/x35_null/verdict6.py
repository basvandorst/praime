import math,sys
import verdict1 as v
def primes_to(z):
    return [p for p in range(3,z+1,2) if all(p%q for q in range(3,int(p**.5)+1,2))]
def exact_terms(X,z0):
    ps=primes_to(z0);w=2.0
    for l in ps:w*=l/(l-1)
    N=X//2
    g=[max(math.log(2*k+3.0),w) for k in range(N)]
    Gp=[0.0]*(N+1)
    for k in range(N):Gp[k+1]=Gp[k]+g[k]
    T3=0.0
    for h in range(6,X,6):
        if X-2*h<1:break
        pr=1.0
        for l in ps:pr*=(1-(1 if h%l==0 else 3)/l)
        lo=h//2;hi=(X-h+1)//2
        T3+=2*w**3*pr*(Gp[hi]-Gp[lo])
    corr=0.0
    for k in range(N):
        A=4*min(N-1-k,k)+max(0,N-2*k-1)+max(0,2*k-N+1)
        corr+=(g[k]-w)*A
    return w,T3,8*corr
def run(X,z0,rf,ef,out):
    w,T3,dHL2=exact_terms(X,z0)
    h=v.rdh(ef);T4=h['d4_exact'];T3eng=h['n3x2_hl'];W1=2*h['sumS2W']*(math.log(X)/w)**2
    raw=[];sub=[];dg=[];kf=[]
    for l in open(rf):
        a=l.split();diag=float(a[2]);E2=float(a[7]);L2=float(a[12]);HL2=float(a[22])+dHL2
        raw.append(E2-diag-T3-T4);sub.append(E2-L2-diag-T3-T4+HL2);dg.append(diag);kf.append(L2-HL2)
    n=len(raw);D=sum(dg)/n
    def ms(x):
        m=sum(x)/n;return m,math.sqrt(sum((a-m)**2 for a in x)/(n-1)/n)
    m,se=ms(sub);mr,ser=ms(raw);mk,sek=ms(kf)
    print('x=%d z0=%d w0=%.4f n=%d  D = %.6e  T3/D = %.4f  T4/D = %.4f'%(X,z0,w,n,D,T3/D,T4/D),file=out)
    print('  engine log-weight T3 (lgamma form, as for the primes) - exact T3 of the control: %+.4f percent of D'%(100*(T3eng-T3)/D),file=out)
    print('  eps_null,log = %+.4f +- %.4f percent of D (L_2 subtracted; single-realisation sd %.2f)'%(-100*m/D,100*se/D,100*se*math.sqrt(n)/D),file=out)
    print('  without the L_2 subtraction: %+.4f +- %.4f ; (true - HL)[sum L_2^2] = %+.4f +- %.4f percent of D'%(-100*mr/D,100*ser/D,100*mk/D,100*sek/D),file=out)
    return -100*m/D,100*se/D,100*(T3eng-T3)/D
if __name__=='__main__':
    f=open('verdict_x35_6.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    out=Tee()
    e,s,d=run(262144,31,'c6/r_262144_31.txt','c6/hl_262144_31.txt',out)
    if abs(e)>2.58*s and abs(e)>0.5:vd='BIASED'
    elif abs(e)<=0.35 and abs(e)<=2.58*s and s<=0.25:vd='UNBIASED'
    else:vd='UNDECIDED'
    print('VERDICT 6 (log weights): eps_null,log = %+.4f +- %.4f percent of D (%.2f sd) -> %s ; engine T3 check %s (|.| <= 0.05)'%(e,s,e/s,vd,'PASS' if abs(d)<=0.05 else 'FAIL'),file=out)
