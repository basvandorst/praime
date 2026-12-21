const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannRecursion,riemannPoint};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);let t=Date.now();
{let p=1,n=0,bad=[];while(p<7700){let q=p+1;while(!isP(q))q++;if(m.riemannRecursion(p,1,10000)!==q){bad.push(q);if(bad.length>5)break;}p=q;n++;}
 console.log(`131 chain from 1 with 10000 zeros to 7700: ${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`);}
const reach=(f,K)=>{let p=1;while(p<40000){let q=p+1;while(!isP(q))q++;if(f(p,K)!==q)return q;p=q;}return null;};
console.log('first wrong prime: zeros → 131 recursion | 126 odd spikes | 128 decoder');
for(const K of [1,10,50,100,200,500,1000,2000,5000]){const r=reach((p,k)=>m.riemannRecursion(p,1,k),K),o=reach(m.riemannPoint,K),d=reach((p,k)=>m.riemannDecode(p,1,k),K);console.log(`  ${String(K).padStart(5)} zeros: ${r} (${(r/G[K-1]).toFixed(2)}·γ) | ${o} | ${d} (${(d/G[K-1]).toFixed(2)}·γ)`);}
