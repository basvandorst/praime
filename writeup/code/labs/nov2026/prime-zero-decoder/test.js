const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('const PSI_LIMIT');
let zval=575;
const $=id=>({value:zval});
const mod=new Function('$',js.slice(a,b)+';return {zetaZeros,explicitPsi,riemannNext,psiData,zeroCount,Zt};')($);
let t0=Date.now();const G=mod.zetaZeros(10000);console.log('zeros',G.length,'last',G[G.length-1].toFixed(4),'ms',Date.now()-t0);
console.log('g31..33',G[30].toFixed(5),G[31].toFixed(5),G[32].toFixed(5),'g100',G[99].toFixed(5),'g1000',G[999].toFixed(5),'g10000',G[9999]&&G[9999].toFixed(4));
const {base,lam}=mod.psiData(1,1000);let psi=0,worst=0;
function truePsi(x){let s=0;for(let n=1;n<=x;n++)s+=lam[n-1];return s;}
for(const [x,K] of [[50.5,200],[100.5,1000],[500.5,5000],[999.5,10000]]){console.log('x',x,'K',K,'true',truePsi(x).toFixed(4),'formula',mod.explicitPsi(x,K).toFixed(4));}
const d=mod.psiData(1000,1100);let chk=0;{const sv=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};for(let p=2;p<1000;p++)if(sv(p)){for(let q=p;q<1000;q*=p)chk+=Math.log(p);}}
console.log('base psi(999)',d.base.toFixed(6),chk.toFixed(6));
for(const s of [250,575,750,900,1000]){zval=s;const K=mod.zeroCount();let ok=0,tot=0,bad=[];const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
 for(let p=2;p<=1000;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=mod.riemannNext(p,K);if(y===q)ok++;else if(bad.length<5)bad.push(p+'->'+y);}
 console.log('K',K,'next-prime exact',ok,'/',tot,bad.join(' '));}
