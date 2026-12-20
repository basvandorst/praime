import math,sys
import verdict1 as v
X29='/home/bas/tien-experimenten/nacht/x29_cbands/cal/'
def wz(z):
    sv=bytearray([1])*(z+1)
    w=2.0
    for p in range(3,z+1,2):
        if sv[p]:
            w*=p/(p-1)
            if p*p<=z:sv[p*p::2*p]=bytearray(len(sv[p*p::2*p]))
    return w
def hl2(f):
    a=open(f).read().split();vals=[float(q) for q in a[3:]]
    return vals[19]
def run(x,zs,zmain,out,D1='c1',D3='c3',XF=None):
    N=x//2;wt=math.log(x)
    Csum=sum(2*(N-j)+2*max(0,(N-j)-j) for j in range(1,N))
    def piece(z,engfile,hl2file,d4_override=None):
        h=v.rdh(engfile);wzz=h['w']
        D=wt*wt*h['sumSW'];T3=h['n3x2_hl']*wt/wzz;T4=h['d4_exact'] if d4_override is None else d4_override
        w_hl2=wz(z) if z else wz(10000000)
        H=hl2(hl2file)+16*((wt-w_hl2)/2)*Csum
        return dict(D=D,T3=T3,T4=T4,H=H,W1=2*h['sumS2W'],Q=D+T3+T4-H)
    rows=[]
    for z in zs:
        rows.append((z,piece(z,(f'{D1}/hlex_{x}_{z}.txt' if z==zmain else f'{D3}/hlex_{x}_{z}.txt'),f'{D3}/hl2_{x}_{z}.txt')))
    hf=v.rdh(XF or X29+f'hlex{x}.txt')
    inf=piece(0,f'{D3}/hlex_{x}_{zs[-1]}.txt',f'{D3}/hl2_{x}_inf.txt',hf['d4_exact'])
    rows.append(('inf',inf))
    print('x=%d, constant weight w = ln x = %.4f in every row; units: percent of D (D = w^2 sum S (x-h)), W1/D = %.5f'%(x,wt,inf['W1']/inf['D']),file=out)
    print('   z        T3/D     T4/D    HL[sum L_2^2]/D   HLQ_2/D = (D+T3+T4-HL2)/D   | T4(z)-T4(inf)  HL2(z)-HL2(inf)  HLQ_2(z)-HLQ_2(inf)  (percent of D)   same in W1',file=out)
    for z,p in rows:
        print('   %-8s %7.3f %8.3f %10.3f %14.3f              | %+9.3f %+14.3f %+16.3f                    %+.3f %+.3f %+.3f'%(z,100*p['T3']/p['D'],100*p['T4']/p['D'],100*p['H']/p['D'],100*p['Q']/p['D'],100*(p['T4']-inf['T4'])/inf['D'],100*(p['H']-inf['H'])/inf['D'],100*(p['Q']-inf['Q'])/inf['D'],(p['T4']-inf['T4'])/inf['W1'],(p['H']-inf['H'])/inf['W1'],(p['Q']-inf['Q'])/inf['W1']),file=out)
    return 100*(rows[0][1]['Q']-inf['Q'])/inf['D']
if __name__=='__main__':
    f=open('verdict_x35_3.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    tee=Tee()
    a=run(131072,[719,2879,11519,65521],719,tee)
    b=run(262144,[1061,4243,16001,131071],1061,tee)
    m=(a+b)/2
    print('P3: HLQ_2(z_main) - HLQ_2(inf) = %+.3f, %+.3f percent of D (mean %+.3f) -> %s'%(a,b,m,'ROBUST (|.| <= 0.35)' if abs(a)<=0.35 and abs(b)<=0.35 else 'NOT ROBUST at the scale of eps'),file=tee)
