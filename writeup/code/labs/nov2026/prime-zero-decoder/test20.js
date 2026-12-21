const fs=require('fs');const html0=fs.readFileSync(process.argv[2],'utf8');
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
function load(lo){const html=html0.replace('__CLSLO__',String(lo));const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
 const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
 return new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannClass};')($);}
for(const lo of [5,17,50,100,300]){const m=load(lo);const G=m.zetaZeros(10000);let p=1,n=0,bad=[];while(p<10300){let q=p+1;while(!isP(q))q++;if(m.riemannClass(p,1,10000)!==q){bad.push(q);if(bad.length>3)break;}p=q;n++;}
 console.log(`start ${lo}: chain from 1 to 10300 with both zero sets: ${n} primes, wrong at [${bad.join(', ')}]`);}
{const m=load(100);const G=m.zetaZeros(10000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return k;};
 for(const [S,N] of [[3000,4000],[8000,9000]]){const K=cnt(0.1*Math.PI*(N+60))+1;let a=0,b=0,tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannClass(p,S,K)===q)a++;if(m.riemannDecode(p,S,K,1,true)===q)b++;}
  console.log(`circle ${S}-${N}, zeta zeros up to γ = ${G[K-1].toFixed(0)} (${K} of them): with the second set ${a}/${tot}, zeta only (134) ${b}/${tot}`);}
 const reach=(f)=>{let p=1;while(p<12000){let q=p+1;while(!isP(q))q++;if(f(p)!==q)return q;p=q;}return null;};
 console.log('first wrong prime by zeta zeros K (class formula | 134): '+[50,100,200,500,1000,2000].map(K=>`${K}: ${reach(p=>m.riemannClass(p,1,K))} (${(reach(p=>m.riemannClass(p,1,K))/G[K-1]).toFixed(2)}γ) | ${reach(p=>m.riemannDecode(p,1,K,1,true))}`).join('   '));}
