"""P1: reproduce h180's published figures at Y=1e10 with h280/passlib.py."""
import sys, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h280')
from passlib import block_passages

d = block_passages(10**10)
B, nar = d['B'], d['narrow']
print("npass           %d" % d['npass'])
print("narrow          %d" % int(nar.sum()))
print("C_tilt (all)    %.4f" % B.sum())
print("narrow net      %.4f" % B[nar].sum())
print("narrow sum|B|   %.4f" % np.abs(B[nar]).sum())
print("narrow rms      %.4f" % np.sqrt((B[nar]**2).mean()))
res = ~nar
print("resolved net    %.3f" % B[res].sum())
print("resolved sum|B| %.4f" % np.abs(B[res]).sum())
