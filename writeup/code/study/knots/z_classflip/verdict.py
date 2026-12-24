import numpy as np, sys
def load(f):
    z=np.load(f); rb=z['rb']; nb=24
    g=lambda n: z['a_'+n]; gb=lambda n: z['b_'+n]
    V1=g('T1')/g('P1'); V3=g('T3')/g('P3'); VA=g('TA')/g('P'); VB=g('TB')/g('P'); D=2*g('AB')/g('P')
    bV1=gb('T1')/gb('P1'); bV3=gb('T3')/gb('P3'); bVA=gb('TA')/gb('P'); bVB=gb('TB')/gb('P')
    se=lambda b: b.std(0)
    # identities
    I1=np.abs((g('T1')+g('T3'))-0.5*(g('TA')+g('TB'))).max(); I2=np.abs((g('T1')-g('T3'))-g('AB')).max()
    def comb(T,P,bT,bP,bins): 
        v=T[bins].sum()/P[bins].sum(); bv=bT[:,bins].sum(1)/bP[:,bins].sum(1); return v,bv.std()
    return dict(z=z,rb=rb,V1=V1,V3=V3,VA=VA,VB=VB,D=D,se1=se(bV1),se3=se(bV3),seA=se(bVA),seB=se(bVB),seS=se(bV1+bV3),seD=se(bV1-bV3),I1=I1,I2=I2,comb=comb,g=g,gb=gb)
for f in sys.argv[1:]:
    d=load(f); z=d['z']; rb=d['rb']; print('=== %s  N=%d xc=%.0f  identity max|I1|=%.3g max|I2|=%.3g'%(f,z['N'],z['xc'],d['I1'],d['I2']))
    print(' bin              n     V1 +- se      V3 +- se     V1+V3 +- se   V1-V3 +- se    VA +- se     VB +- se')
    for b in range(24):
        print(' [%5.3f,%5.3f) %6d  %+.4f %.4f  %+.4f %.4f  %+.4f %.4f  %+.4f %.4f  %+.4f %.4f  %+.4f %.4f'%(rb[b],rb[b+1],z['cnt'][b],d['V1'][b],d['se1'][b],d['V3'][b],d['se3'][b],d['V1'][b]+d['V3'][b],d['seS'][b],d['V1'][b]-d['V3'][b],d['seD'][b],d['VA'][b],d['seA'][b],d['VB'][b],d['seB'][b]))
    g=d['g']; gb=d['gb']
    for name,bins in (('dip [1.174,1.954)',[16,17]),('exc [4.194,6.977)',[21,22]),('low r<0.153',list(range(8)))):
        v1,s1=d['comb'](g('T1'),g('P1'),gb('T1'),gb('P1'),bins); v3,s3=d['comb'](g('T3'),g('P3'),gb('T3'),gb('P3'),bins)
        vA,sA=d['comb'](g('TA'),g('P'),gb('TA'),gb('P'),bins); vB,sB=d['comb'](g('TB'),g('P'),gb('TB'),gb('P'),bins)
        print(' %s: V1=%+.4f+-%.4f (%.1f se)  V3=%+.4f+-%.4f (%.1f se)  VA=%+.4f+-%.4f VB=%+.4f+-%.4f'%(name,v1,s1,v1/s1,v3,s3,v3/s3,vA,sA,vB,sB))
    S=d['V1']+d['V3']; bins=range(16,23); chi=sum((S[b]/d['seS'][b])**2 for b in bins); print(' (B) chi^2/7 of V1+V3 over [1.174,6.977): %.2f'%(chi/7))
    Dd=d['V1']-d['V3']; print(' (B) low-r |V1-V3|/se per bin:', ' '.join('%.1f'%(abs(Dd[b])/d['seD'][b]) for b in range(8)))
    # exploratory: k mod 4 split
    for q,kc in ((0,1),(1,3)):
        VA=z['q_TA'][q]/z['q_P'][q]; VB=z['q_TB'][q]/z['q_P'][q]
        print(' k=%d mod4: VA dip %+.4f exc %+.4f | VB dip %+.4f exc %+.4f   (k=1: psi cond k even, twist cond 4k odd; k=3: psi cond k odd, twist cond 4k even)'%(kc,(z['q_TA'][q][16:18].sum()/z['q_P'][q][16:18].sum()),(z['q_TA'][q][21:23].sum()/z['q_P'][q][21:23].sum()),(z['q_TB'][q][16:18].sum()/z['q_P'][q][16:18].sum()),(z['q_TB'][q][21:23].sum()/z['q_P'][q][21:23].sum())))
    # VB(r) vs VA(4r): 4r shifts by log4/ (log9-log0.02)*24 = 5.4 bins
    print(' VA(4r) vs VB(r) (bin b+5/6):', ' '.join('[%+.3f|%+.3f]'%(d['VB'][b],0.5*(d['VA'][b+5]+d['VA'][b+6])) for b in range(10,18)))
