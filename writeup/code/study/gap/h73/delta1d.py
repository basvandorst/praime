"""Delta = I_B - I = int_0^8 lam^(-1/3) [E(lam) - P_edge(lam)] dlam, with the phi-integrals done in closed form
(E_phi and P_phi are elementary in phi; mpmath quad in phi at high precision as a check), then 1-D quad in lambda."""
import mpmath as mp
mp.mp.dps = 25
def E_phi(lam, phi):
    w0 = 2*mp.sqrt(2*phi/lam)
    return w0 - 1 if phi >= lam/8 else (1 - w0)*(2*mp.sqrt(2*(1+phi)/lam) - 1)
def P_phi(lam, phi):
    w0 = 2*mp.sqrt(2*phi/lam)
    return min(w0 - 1, 1) if phi >= lam/8 else (1 - w0)*min(2*mp.sqrt(2*(1+phi)/lam) - 1, 1)
def pts(lam):
    p = {mp.mpf(0), mp.mpf(1)}
    for q in (lam/8, lam/2, lam/2 - 1):
        if 0 < q < 1: p.add(q)
    return sorted(p)
def phi_int(f, lam):
    b = pts(lam); return mp.fsum(mp.quad(lambda p: f(lam, p), [b[i], b[i+1]]) for i in range(len(b)-1))
def D(lam): return phi_int(lambda l, p: E_phi(l, p) - P_phi(l, p), lam)
def Pl(lam): return phi_int(P_phi, lam)
def El(lam): return phi_int(E_phi, lam)
cuts = [mp.mpf(0), mp.mpf(2), mp.mpf(4), mp.mpf(8)]
w = lambda l: l**(-mp.mpf(1)/3)
Delta = mp.fsum(mp.quad(lambda l: w(l)*D(l), [cuts[i], cuts[i+1]]) for i in range(3))
B02 = mp.quad(lambda l: w(l)*Pl(l), [0, 2]); B08 = B02 + mp.fsum(mp.quad(lambda l: w(l)*Pl(l), [cuts[i], cuts[i+1]]) for i in (1, 2))
A08 = mp.fsum(mp.quad(lambda l: w(l)*El(l), [cuts[i], cuts[i+1]]) for i in range(3))
B0 = mp.mpf(3)/2*mp.mpf(2)**(mp.mpf(2)/3) - mp.mpf(3)/20*mp.mpf(2)**(mp.mpf(5)/3)
print("Delta =", Delta); print("A(0,8) =", A08); print("B(0,8) =", B08, " B(0,2) =", B02, " closed B0 =", B0)
I = mp.mpf('2.712520'); print("I_B =", I + Delta, "+- 1e-5"); print("C_B = 2 I_B/pi^2 =", 2*(I+Delta)/mp.pi**2, " c'_B =", 2**(mp.mpf(1)/3)*2*(I+Delta)/mp.pi**2, " B/V =", (I+Delta)/I)
print("identify Delta:", mp.identify(Delta, ['pi','log(2)','2**(1/3)','2**(2/3)','sqrt(2)','sqrt(3)','3**(1/3)']))
print("identify A08:", mp.identify(A08, ['pi','log(2)','2**(1/3)','2**(2/3)','sqrt(2)','sqrt(3)','3**(1/3)']))
