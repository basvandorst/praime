const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannTwoPoint,riemannRecursion};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);
function chain(f,lim){let p=1,n=0,bad=[],t=Date.now();while(p<lim){let q=p+1;while(!isP(q))q++;if(f(p)!==q){bad.push(q);if(bad.length>4)break;}p=q;n++;}return `${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`;}
console.log('two-point, 10000 zeros, chain from 1 to 12400:',chain(p=>m.riemannTwoPoint(p,1,10000),12400));
console.log('left-sample, 10000 zeros, chain from 1 to 15600:',chain(p=>m.riemannDecode(p,1,10000,1,true),15600));
console.log('search decoder regression to 6000:',chain(p=>m.riemannDecode(p,1,10000),6000));
const reach=f=>{let p=1;while(p<40000){let q=p+1;while(!isP(q))q++;if(f(p)!==q)return q;p=q;}return null;};
console.log('first wrong prime by zeros:  two-point | left-sample | search decoder | recursion 131');
for(const K of [10,50,100,200,500,1000,2000,5000]){const r=[reach(p=>m.riemannTwoPoint(p,1,K)),reach(p=>m.riemannDecode(p,1,K,1,true)),reach(p=>m.riemannDecode(p,1,K)),reach(p=>m.riemannRecursion(p,1,K))];
 console.log(`  ${String(K).padStart(5)}: `+r.map(v=>`${v} (${(v/G[K-1]).toFixed(2)}γ)`).join(' | '));}
