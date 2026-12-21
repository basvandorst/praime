const fs=require('fs');const html0=fs.readFileSync(process.argv[2],'utf8');
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
function load(lo){const html=html0.split('__LO24__').join(String(lo));const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
 const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
 return new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannClass,riemannMod24};')($);}
for(const lo of [100,300,600,1000]){const m=load(lo);m.zetaZeros(1200);let p=1,n=0,bad=[],t=Date.now();while(p<16000){let q=p+1;while(!isP(q))q++;if(m.riemannMod24(p,1,1200)!==q){bad.push(q);if(bad.length>3)break;}p=q;n++;}
 console.log(`given the primes below ${lo}: chain to 16000 with zeros below height 1050: ${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`);}
{const m=load(600);const G=m.zetaZeros(10000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return k;};
 for(const [S,N] of [[3000,4000],[8000,9000],[15000,16000]]){const K=cnt(0.02*Math.PI*Math.max(N,6600)+ (N<4000?140:10))+1;let a=0,b=0,c=0,tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannMod24(p,S,K)===q)a++;if(m.riemannClass(p,S,K)===q)b++;if(m.riemannDecode(p,S,K,1,true)===q)c++;}
  console.log(`circle ${S}-${N}, zeros below height ${G[K-1].toFixed(0)}: eight sets ${a}/${tot}, two sets ${b}/${tot}, zeta only ${c}/${tot}`);}
 const reach=(f)=>{let p=1;while(p<17000){let q=p+1;while(!isP(q))q++;if(f(p)!==q)return q;p=q;}return null;};
 console.log('first wrong prime by height: '+[50,100,200,400,700].map(K=>{const r=reach(p=>m.riemannMod24(p,1,K));return `height ${G[K-1].toFixed(0)}: ${r} (${(r/G[K-1]).toFixed(1)}γ)`}).join('   '));}
