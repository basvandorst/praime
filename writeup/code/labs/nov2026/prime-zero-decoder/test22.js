const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannClass,riemannMod24,LCHI4,L24};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(2000);console.log('unpacked: LCHI4',m.LCHI4.length,m.LCHI4.slice(0,3),m.LCHI4[m.LCHI4.length-1],'| sets',m.L24.map(c=>c.d+':'+(c.z?c.z.length:'zeta')).join(' '));
let K=0;while(G[K]<=2198)K++;
let p=1,n=0,bad=[],t=Date.now();while(p<34800){let q=p+1;while(!isP(q))q++;if(m.riemannMod24(p,1,K)!==q){bad.push(q);if(bad.length>3)break;}p=q;n++;}
console.log(`136 chain from 1 to 34800 with ${K} zeta zeros (height 2198) and the seven tables: ${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`);
p=1;n=0;bad=[];while(p<10300){let q=p+1;while(!isP(q))q++;if(m.riemannClass(p,1,2000)!==q){bad.push(q);if(bad.length>3)break;}p=q;n++;}
console.log(`135 regression, chain to 10300: ${n} primes, wrong at [${bad.join(', ')}]`);
