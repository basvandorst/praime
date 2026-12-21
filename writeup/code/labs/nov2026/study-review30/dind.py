# Independent D(delta): mpmath closed-form-ish D0, actual sum, tail with exact S(T+) boundary correction.
import mpmath as mp, numpy as np, math, json
mp.mp.dps=30
Z=np.array([float(l) for l in open('/home/bas/praime/writeup/data/riemann/zeros_9999_flint.txt') if l.strip()])
Zm=[mp.mpf(l.strip()) for l in open('/home/bas/praime/writeup/data/riemann/zeros_9999_flint.txt') if l.strip()]
T=Zm[-1]; NT=len(Zm)
EG=mp.euler; B=1-EG-mp.log(2*mp.pi)
def fz(t,d):  # f(t) = |(1+d)^(1/2+it)-1|^2/(d(1/4+t^2)) * 2  (both signs)
    z=mp.power(1+d, mp.mpf(1)/2+1j*t)-1
    return 2*abs(z)**2/(d*(mp.mpf(1)/4+t*t))
def D0(d):
    d=mp.mpf(d); u=mp.log1p(d); a=2+d; b=2*mp.sqrt(1+d)
    # (2/d) * (1/2pi) * int_0^inf ln(t/2pi) (a - b cos ut)/(t^2+1/4) dt
    I1 = a*(mp.pi*mp.log(mp.mpf(1)/2) - mp.log(2*mp.pi)*mp.pi)   # int ln(t/2pi)/(t^2+1/4)
    g=lambda t: mp.log(t/(2*mp.pi))/(t*t+mp.mpf(1)/4)
    I2 = mp.quadosc(g,[0,mp.inf],omega=u)  # int ln(t/2pi) cos(ut)/(t^2+1/4)
    # quadosc integrates g(t) * ? -> no: quadosc integrates the full integrand; redo
    return None
def D0b(d):
    d=mp.mpf(d); u=mp.log1p(d); a=2+d; b=2*mp.sqrt(1+d)
    I1 = a*mp.pi*(mp.log(mp.mpf(1)/2) - mp.log(2*mp.pi))
    h=lambda t: mp.log(t/(2*mp.pi))*mp.cos(u*t)/(t*t+mp.mpf(1)/4)
    per=2*mp.pi/u
    # 0..per piece with singular log split, then sum over periods with extrapolation
    I2a = mp.quad(h,[0,mp.mpf(1)/4,1,4,per]) if per>4 else mp.quad(h,[0,per])
    I2b = mp.nsum(lambda k: mp.quad(h,[per*k,per*(k+mp.mpf(1)/2),per*(k+1)]),[1,mp.inf])
    I2=I2a+I2b
    return (2/d)*(I1-b*I2)/(2*mp.pi)
def HL(d):
    d=mp.mpf(d); return mp.log(1/d)+B+(1+d)*mp.log1p(d)/d-1
def D(d, mode):
    d=mp.mpf(d); u=float(mp.log1p(d)); s=math.sqrt(1+float(d)); dd=float(d)
    zs = float(2*np.sum(((1+dd)+1-2*s*np.cos(Z*u))/(0.25+Z*Z))/dd)
    # tail int_T^inf f dN0, N0' = ln(t/2pi)/2pi, mpmath period-wise
    uu=mp.log1p(d); per=2*mp.pi/uu
    F=lambda t: fz(t,d)*mp.log(t/(2*mp.pi))/(2*mp.pi)
    k0=int(mp.floor(T/per))+1
    tail = mp.quad(F,[T,per*k0]) + mp.nsum(lambda k: mp.quad(F,[per*k,per*(k+mp.mpf(1)/2),per*(k+1)]),[k0,mp.inf])
    if mode=='S':   # boundary correction f(T)*(7/8 - E(T+)), E-7/8 = S(T+) + r(T) with S via theta
        ST = NT - mp.siegeltheta(T)/mp.pi - 1
        corr = -fz(T,d)*ST
    else: corr=0
    return zs + tail + corr, ST if mode=='S' else None
out=[]
for d in (0.1,0.01,0.002):
    d0=D0b(d); h=HL(d)
    Dv,ST=D(d,'S'); Dn,_=D(d,'none')
    r=dict(delta=d, D0=float(d0), HL=float(h), D0mHL=float(d0-h), D_Scorr=float(Dv), D_nocorr=float(Dn), S_Tplus=float(ST),
           ratio_Scorr=float((Dv-h)/d), ratio_nocorr=float((Dn-h)/d), c2_est=float(((Dv-h)/d-mp.mpf(7)/4)/d))
    print(r, flush=True); out.append(r)
json.dump(out,open('dind.json','w'),indent=1)
