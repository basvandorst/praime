const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zv=1120;const $=id=>({value:zv});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroCount,riemannDecode,riemannRecursion};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
let t=Date.now();const G=m.zetaZeros(30000);const T=G[G.length-1];
const N=T=>T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E))+7/8;
console.log(`${G.length} zeros in ${Date.now()-t} ms; last ${T.toFixed(4)}; counting formula at that height ${N(T).toFixed(1)}; zero 10000 = ${G[9999].toFixed(4)} (9877.7827), zero 20000 = ${G[19999].toFixed(4)} (18046.5…), slider max gives ${m.zeroCount()}`);
let mind=9,at=0;for(let i=1;i<G.length;i++){if(G[i]-G[i-1]<mind){mind=G[i]-G[i-1];at=G[i];}}console.log('closest pair of zeros found:',mind.toFixed(4),'near',at.toFixed(2));
for(const [S,N2] of [[20000,21000],[30000,31000],[40000,41000]]){t=Date.now();let ok=0,ok2=0,tot=0;for(let p=S;p<=N2;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,30000,1,true)===q)ok++;if(m.riemannDecode(p,S,30000)===q)ok2++;}
 console.log(`circle ${S}-${N2} with 30000 zeros: left-sample 134 ${ok}/${tot}, search 128 ${ok2}/${tot} [${Date.now()-t} ms]`);}
