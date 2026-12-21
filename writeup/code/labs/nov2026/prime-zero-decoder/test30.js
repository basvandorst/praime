const fs=require('fs');
const load=p=>{const html=fs.readFileSync(p,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
 const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zv=1425;const $=id=>({value:zv});return new Function('$',js.slice(a,b)+';return {zetaZeros,zeroCount,riemannDecode,riemannAuto,Zt};')($);};
const neu=load(process.argv[2]),old=load('$LIVE_SITE/public/prime.html');
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
let t=Date.now();const A=old.zetaZeros(100000);const tOld=Date.now()-t;t=Date.now();const Bz=neu.zetaZeros(100000);const tNew=Date.now()-t;
let md=0,mis=0;const n=Math.min(A.length,Bz.length);for(let i=0;i<n;i++){const d=Math.abs(A[i]-Bz[i]);if(d>1e-6)mis++;md=Math.max(md,d>1e-6?0:d);}
console.log(`100000 zeros: old finder ${tOld} ms, new finder ${tNew} ms; zeros differing by more than 1e-6: ${mis}; largest difference among the rest ${md.toExponential(1)}`);
t=Date.now();const G=neu.zetaZeros(500000);const T=G[G.length-1];const N=T=>T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E))+7/8;
console.log(`500000 zeros in ${Date.now()-t} ms more; got ${G.length}; last ${T.toFixed(3)}; counting formula at that height ${N(T).toFixed(1)}`);
for(const [S,N2] of [[300000,300400],[590000,590400]]){t=Date.now();let ok=0,tot=0;for(let p=S;p<=N2;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(neu.riemannDecode(p,S,500000,1,true)===q)ok++;}
 console.log(`circle ${S}-${N2} with 500000 zeros: 134 ${ok}/${tot} [${Date.now()-t} ms]`);}
