const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);let t=Date.now();
{let p=1,n=0,bad=[];while(p<15600){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,10000)!==q){bad.push(q);if(bad.length>5)break;}p=q;n++;}
 console.log(`regression, 128 chain from 1 to 15600: ${n} primes, wrong at [${bad.join(', ')}] [${Date.now()-t} ms]`);}
for(const [S,N,d] of [[1,1000,3],[1,1000,20],[20000,21000,3],[29000,30000,3],[30000,31000,6],[49000,50000,20],[60000,61000,20],[100000,100600,20]]){t=Date.now();let ok=0,tot=0,bad=[];
 for(let p=Math.max(2,S);p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,10000,d);if(y===q)ok++;else if(bad.length<3)bad.push(p+'->'+y);}
 console.log(`sieve by first ${String(d).padStart(2)} primes, circle ${S}-${N}, 10000 zeros: ${ok}/${tot} ${bad.join(' ')} [${Date.now()-t} ms]`);}
