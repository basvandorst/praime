from ana29 import *
XS=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
for x in XS:
    rows,g=perbin(x,f'cal/e{x}.txt',f'cal/l{x}.txt',f'cal/hl{x}.txt')
    tot=agg(rows,0,32)
    k=g['V']/g['x2D']
    print(f"{x:9d} W1/D {tot['w1']:.5f} craw {tot['craw']:.3f} cnl {tot['cnl']:.3f} ccorr(Kth) {tot['cnl']+1.771*g['x2D']/tot['w1']:.3f} Vx {k:.3f} x2D/W1 {g['x2D']/tot['w1']:.4f} kap {g['kappa']:.5f} sumE2chk {sum(r['E2'] for r in rows)/g['kappa']-1:.1e}")
    out=[]
    for a,b in BANDS:
        s=agg(rows,a,b)
        out.append(f"{s['craw']:6.2f}/{s['cnl']:6.2f}(T4 {s['ct4']:.2f}, Vsh {s['v']/g['V']:.3f}, w {s['w1']/tot['w1']:.3f})")
    print('   ',' '.join(out))
