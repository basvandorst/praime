s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:50],s.count(a)); s=s.replace(a,b)
rep('function lxLeanB(N,ks){const J=300,QB=400,','function lxLeanB(N,ks){const J=3000,QB=150,')
rep('''  for(let i=0;i<ks.length;i++){const k=ks[i];let C=1;if(k>0&&k%j===0){const t=Math.round(Math.sqrt(k/j));if(t*t*j===k)C=0;}
   for(let a=0;C&&a<sm.length;a++){const q=sm[a];let w;if(q===2)w=j%2?1:(k%2?0:2);else if(!inv[a])w=k%q===0?q:0;else w=1+LT[a][((k%q)+q)%q*inv[a]%q];C*=(1-w/q)/(1-1/q);}
   if(!C)continue;''','''  for(let i=0;i<ks.length;i++){const k=ks[i];let C=1;if(k>0&&k%j===0){const t=Math.round(Math.sqrt(k/j));if(t*t*j===k)C=0;}
   for(let a=0;C&&a<sm.length;a++){const q=sm[a],r=KM[a][i];C*=q===2?(j%2?1:(r?2:0)):!inv[a]?(r?q/(q-1):0):FQ[a][1+LT[a][r*inv[a]%q]];}
   if(!C)continue;''')
rep(''' let kmax=0;for(const k of ks)if(k>kmax)kmax=k;''',''' let kmax=0;for(const k of ks)if(k>kmax)kmax=k;const KM=sm.map(q=>Uint8Array.from(ks,k=>((k%q)+q)%q)),FQ=sm.map(q=>[1,(1-1/q)/(1-1/q),(1-2/q)/(1-1/q)]);''')
rep('''const ks=[],kb=[];for(let k=1;k<=K;k++){ks.push(k);kb.push(-k);}const Bv=lxLeanB(N,ks),Bb=lxLeanB(N,kb),Sv=new Float64Array(K),Sb=new Float64Array(K);''','''const ks=[];for(let k=1;k<=K;k++)ks.push(k);const Bv=lxLeanB(N,ks),Sv=new Float64Array(K),Sb=new Float64Array(K);''')
rep('out.le={K,np:pr.length,a:st(Sv,Bv),b:st(Sb,Bb),grp,s1:Sv[0],b1:Bv[0],sm1:Sb[0],bm1:Bb[0]};','out.le={K,np:pr.length,a:st(Sv,Bv),grp,s1:Sv[0],b1:Bv[0],sm1:Sb[0]};')
rep('summed over all square-free k up to 300 it gives the expectation','summed over all square-free k up to 3,000 it gives the expectation')
rep('and what is left after the prediction has a spread of ${f(e.a.sdR)}, the size of the coin flips.','and what is left after the prediction has a spread of ${f(e.a.sdR)}, no more than the coin flips. The sum stops at k = 3,000, which leaves the expectation a little short: with k up to 30,000 the slope at N = 500,000 falls from 1.07 to 1.05.')
rep(''' For the numbers before a prime, p − n, the same test gives slope ${e.b.slope.toFixed(2)} ± ${e.b.err.toFixed(2)} and correlation ${e.b.cor.toFixed(2)} (n = 1: ${sg(e.sm1)}, expected ${sg(e.bm1)}).''',''' The numbers before a prime, p − n, follow the same rule with the primes k·m² + n (for n = 1 the count is ${sg(e.sm1)}).''')
rep('''t.fill(-1,0,p);let sq=0;for(let x=0;x<p;x++){t[sq]=1;sq+=2*x+1;if(sq>=p)sq-=p;if(sq>=p)sq%=p;}t[0]=0;let s=0;
    for(let x=0;x<p;x++){let f=((x+a2)%p+p)%p;f=f*x%p;f=((f+a4)%p+p)%p;f=f*x%p;f=((f+a6)%p+p)%p;s+=t[(a3*a3+4*f)%p];}''','''t.fill(-1,0,p);let sq=0,od=1;for(let x=0;x<p;x++){t[sq]=1;sq+=od;if(sq>=p)sq-=p;od+=2;if(od>=p)od-=p;}t[0]=0;let s=0;
    const md=v=>((v%p)+p)%p,d3=md(24);let d0=md(4*a6+a3*a3),d1=md(4+4*a2+4*a4),d2=md(24+8*a2);
    for(let x=0;x<p;x++){s+=t[d0];d0+=d1;if(d0>=p)d0-=p;d1+=d2;if(d1>=p)d1-=p;d2+=d3;if(d2>=p)d2-=p;}''')
open('lx.js','w').write(s)
