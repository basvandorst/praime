import math,sys
import verdict1 as v
def get(f,key):
    for l in open(f):
        a=l.split()
        if a and a[0]==key:return float(a[1])
def run(x,z,out,D3='c3'):
    wt=math.log(x)
    hz=v.rdh(f'{D3}/hlex_{x}_{z}.txt');hb=v.rdh(f'{D3}/hlex_{x}_big.txt');hf=v.rdh(f'{D3}/hlex_{x}_full.txt')
    D=wt*wt*hf['sumSW'];W1=2*hf['sumS2W']
    dD=wt*wt*(hz['sumSW']-hf['sumSW']);dT3=hz['n3x2_hl']*wt/hz['w']-hb['n3x2_hl']*wt/hb['w'];dT4=hz['d4_exact']-hf['d4_exact']
    print('x=%d z_main=%d: (z_main) - (full product), constant weight ln x; D = %.5e, W1/D = %.5f'%(x,z,D,W1/D),file=out)
    print('   dD %+.3f  dT3 %+.3f  dT4 %+.3f percent of D (dT4 = %+.3f W1)'%(100*dD/D,100*dT3/D,100*dT4/D,dT4/W1),file=out)
    res={}
    for W in (2,210,2310):
        dA=get(f'{D3}/h3_{x}_{W}_{z}_0.txt','sumA')-get(f'{D3}/h3_{x}_{W}_inf_0.txt','sumA')
        dQ=dD+dT3+dT4-dA
        line='   W=%-5d d HL[sum L_W^2] %+.3f percent of D (%+.3f W1) -> d HL[sum Q_W^2] (cross term ignored) %+.3f percent of D (%+.3f W1)'%(W,100*dA/D,dA/W1,100*dQ/D,dQ/W1)
        try:
            a1=get(f'{D3}/h3_{x}_{W}_{z}_1.txt','sumA');b1=get(f'{D3}/h3_{x}_{W}_{z}_1.txt','sumB');a2=get(f'{D3}/h3_{x}_{W}_inf_1.txt','sumA');b2=get(f'{D3}/h3_{x}_{W}_inf_1.txt','sumB')
            dX=2*((b1-a1)-(b2-a2))
            line+=' | d cross 2 HL[sum L Q] %+.3f percent of D -> with cross term %+.3f percent of D (%+.3f W1)'%(100*dX/D,100*(dQ-dX)/D,(dQ-dX)/W1)
        except Exception:pass
        print(line,file=out)
        res[W]=100*dQ/D
    return res
if __name__=='__main__':
    f=open('verdict_x35_3b.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    tee=Tee()
    r1=run(8192,149,tee);r2=run(16384,223,tee)
    ok=all(abs(r[W])<=0.35 for r in (r1,r2) for W in (210,2310))
    print('P3b: d HL[sum Q_W^2] for W = 210, 2310 at x = 8192, 16384: %s -> %s'%(' '.join('%+.3f'%r[W] for r in (r1,r2) for W in (210,2310)),'ROBUST (all |.| <= 0.35 percent of D)' if ok else 'NOT ROBUST at the scale of eps'),file=tee)
