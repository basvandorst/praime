import time, random
exec(open('v0931.py').read().split('test=[')[0])
durer=[16,3,2,13,5,10,11,8,9,6,7,12,4,15,14,1]
random.seed(1); sh=durer[:]; random.shuffle(sh)
t=time.time(); print("Durer shuffled:",exists(sh,34), "%.3fs"%(time.time()-t))
bad=[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,17]
t=time.time(); print("non-magic set:",exists(bad,34), "%.3fs"%(time.time()-t))
V=[5,7,29,31,71,73,149,151,17,19,41,43,59,61,137,139]
t=time.time(); print("Vantieghem:",exists(V,258),"%.3fs"%(time.time()-t))
W=[3,5,11,13,17,19,29,31,41,43,59,61,71,73,101,103]
t=time.time(); print("smallest 8 pairs S=170:",exists(W,170),"%.3fs"%(time.time()-t))
