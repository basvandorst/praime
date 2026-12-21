const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannMod840};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(30);console.log('zeta zeros below 80:',G.filter(g=>g<=80).length);
let K=0;while(G[K]<=80)K++;K++;
for(const [S,N] of [[30000,30500],[20000,20300],[4000,4400]]){let t=Date.now(),ok=0,tot=0,bad=[];for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannMod840(p,S,K);if(y===q)ok++;else if(bad.length<4)bad.push(p+'->'+y);}
 console.log(`192 sets, circle ${S}-${N}, ${K} zeta zeros (height ${G[K-1].toFixed(1)}): ${ok}/${tot} ${bad.join(' ')} [${Date.now()-t} ms]`);}
