s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:50],s.count(a)); s=s.replace(a,b)
rep('let R=1;for(let i=0;i<K;i++)R=Math.max(R,Math.abs(Sv[i]),Math.abs(Bv[i]));R*=1.04;','const sa=st(Sv,Bv),R=3.6*Math.max(1,sa.sdS);')
rep('out.le={K,np:pr.length,a:st(Sv,Bv),grp,','out.le={K,np:pr.length,a:sa,grp,')
rep('and what is left after the prediction has a spread of ${f(e.a.sdR)}, no more than the coin flips. The sum stops at k = 3,000, which leaves the expectation a little short: with k up to 30,000 the slope at N = 500,000 falls from 1.07 to 1.05.','and what is left after the prediction has a spread of ${f(e.a.sdR)} (coin flips: ${f(Math.sqrt(e.np))}). The sum stops at k = 3,000; a longer one changes little (to k = 30,000, for N = 500,000 and distances up to 1,500: slope 1.05).')
rep('highest point ${f(q.mx)}, lowest ${f(q.mn)}.','highest point ${f(q.mx)}, lowest ${q.mn<0?"−":""}${f(-q.mn)}.')
rep('Here the sum ends at ${c.run.toFixed(2)}, which is ${c.tl.toFixed(2)} × ln N (slope from 1,000 on: ${c.slope.toFixed(2)}); ½ − r = ${(0.5-c.rank).toFixed(1)}.','Here the sum ends at ${mn(c.run.toFixed(2))}, which is ${mn(c.tl.toFixed(2))} × ln ${f(c.Lm)} (slope from 1,000 on: ${mn(c.slope.toFixed(2))}); ½ − r = ${mn((0.5-c.rank).toFixed(1))}.')
rep('if(L==="curve"&&o.cu){const c=o.cu;','if(L==="curve"&&o.cu){const c=o.cu,mn=x=>String(x).replace("-","−");')
rep('out.pa={m,W2,','out.pa={e1:lxLeanB(N,[1])[0],e0:lxLeanB(N,[-1])[0],m,W2,')
rep('Whether the lean lasts is open.','The lean is the expected one. The expected numbers of primes k·m² − 1 (Bateman and Horn), taken with their signs over all square-free k up to 3,000, add up to ${sg(p.e1)}; for p − 1, with the primes k·m² + 1, to ${sg(p.e0)}. The layout “Lean by distance” tests this rule for 3,000 distances at once.')
open('lx.js','w').write(s)
