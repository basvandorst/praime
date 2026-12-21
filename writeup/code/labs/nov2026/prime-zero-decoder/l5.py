import numpy as np, sys, time
from l120 import zeros
T=float(sys.argv[1]); t0=time.time()
z1,im1=zeros(1,1,T); z2,im2=zeros(1,2,T)
np.save("z5_complex.npy",z1); np.save("z5_real.npy",z2)
import math
print(f"complex character mod 5: {len(z1)} zeros in [-{T:.0f}, {T:.0f}] (counting formula {2*(T/(2*math.pi))*math.log(5*T/(2*math.pi*math.e)):.0f}); real: {len(z2)} in (0, {T:.0f}] ({(T/(2*math.pi))*math.log(5*T/(2*math.pi*math.e)):.0f}); imaginary-part checks {im1:.1e} {im2:.1e}; {time.time()-t0:.0f}s")
