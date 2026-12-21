const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zval=0;const $=id=>({value:zval});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannNext,riemannPoint,lambdaHat,zeroCount};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
for(const [lo,hi] of [[1,1000],[2000,3000],[5000,6000]])for(const s of [575,700,750,800,850,900,1000]){zval=s;const K=m.zeroCount();let a=0,b=0,tot=0,bad=[];
 for(let p=Math.max(2,lo);p<=hi;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannNext(p,K)===q)a++;const y=m.riemannPoint(p,K);if(y===q)b++;else if(bad.length<4)bad.push(p+'->'+y);}
 console.log(`${lo}-${hi} K ${String(K).padStart(5)} step ${a}/${tot} pointwise ${b}/${tot} ${bad.join(' ')}`);}
