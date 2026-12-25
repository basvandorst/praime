# (4) area between chord and hyperbola over [z, A], vs N^(3/2)/(2z) and 0.198 N^(7/6); Andrews V bound
import math
for e in [8,10,12,14,16]:
    N=10**e; z=2*(2*N)**(1/3)+1; A=math.sqrt(N)
    area=(A-z)/2*(N/z+N/A)-N*math.log(A/z)
    print(f"N=1e{e} area={area:.4e} N^1.5/(2z)={N**1.5/(2*z):.4e} 0.198N^(7/6)={0.198*N**(7/6):.4e} ratio={area/(0.198*N**(7/6)):.3f}  Nln(A/z)={N*math.log(A/z):.3e}")
