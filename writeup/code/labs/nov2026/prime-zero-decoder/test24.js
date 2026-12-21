const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(30000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return Math.min(30000,k+1);};
function chain(K,lim){let p=1,n=0,bad=[],t=Date.now();while(p<lim){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K,1,true)!==q){bad.push(q);if(bad.length>4)break;}p=q;n++;}return `${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`;}
console.log('134 self-correcting at 0.167πn, 10000 zeros, chain from 1 to 18700:',chain(10000,18700));
console.log('134 with 30000 zeros, chain from 1 to 49000:',chain(30000,49000));
const reach=K=>{let p=1;while(p<60000){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K,1,true)!==q)return q;p=q;}return null;};
console.log('first wrong prime by zeros: '+[10,50,100,200,500,1000,2000,5000,10000].map(K=>{const r=reach(K);return `${K}: ${r} (${(r/G[K-1]).toFixed(2)}γ)`}).join('   '));
