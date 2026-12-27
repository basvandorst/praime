import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, oct as O
octs = [1,2,4,8,16,32,64,128,256,512,1024,2048,4096]
Y = 10**11
print('=== Y = %g  (0.85 Y^(1/6) = %.1f) ===' % (Y, 0.85*Y**(1/6)))
r = O.sweep(Y, octs)
json.dump({str(Y): r}, open('big.json','w'), indent=1)
