const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannMod840,riemannAuto};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(30000);
function chain(f,from,lim){let p=from,n=0,bad=[],t=Date.now();while(p<lim){let q=p+1;while(!isP(q))q++;if(f(p)!==q){bad.push(q);if(bad.length>4)break;}p=q;n++;}return `${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`;}
console.log('137 (192 sets), 22 zeta zeros, chain from 1 to 31700:',chain(p=>m.riemannMod840(p,1,22),1,31700));
console.log('138 automatic, 30000 zeta zeros, chain from 1 to 49000:',chain(p=>m.riemannAuto(p,1,30000),1,49000));
console.log('138 automatic, 22 zeta zeros, chain from 1 to 31700:',chain(p=>m.riemannAuto(p,1,22),1,31700));
