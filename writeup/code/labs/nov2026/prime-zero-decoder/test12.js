const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);let t=Date.now();
{let p=1,n=0,bad=[];while(p<15600){let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,1,10000);if(y!==q){bad.push(q);if(bad.length>5)break;}p=q;n++;}
 console.log(`chain from 1 with 10000 zeros to 15600: ${n} primes, wrong at [${bad.join(', ')}]  [${Date.now()-t} ms]`);}
for(const [S,N] of [[5000,6000],[9000,10000],[14500,15500]]){t=Date.now();let ok=0,tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,10000)===q)ok++;}console.log(`circle ${S}-${N} with 10000 zeros: ${ok}/${tot} [${Date.now()-t} ms]`);}
const reach=K=>{let p=1;while(p<40000){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K)!==q)return q;p=q;}return null;};
console.log('first wrong prime by number of zeros: '+[1,2,10,50,100,200,500,1000,2000,3000,5000].map(K=>`${K}: ${reach(K)} (${(reach(K)/G[K-1]).toFixed(2)}·γ)`).join('   '));
