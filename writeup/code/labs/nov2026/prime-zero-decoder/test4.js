const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zval=0;const $=id=>({value:zval});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannNext,riemannPoint,riemannWheel6,lambdaHat6,zeroCount};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return k;};
for(const [lo,hi] of [[1,1000],[2000,3000],[5000,6000],[8000,9000]]){
 for(const frac of [1/3,1/2,1,2]){const K=Math.min(10000,cnt(frac*Math.PI*hi)+1);let s=[0,0,0],tot=0,bad=[];
  for(let p=Math.max(2,lo);p<=hi;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;[m.riemannNext,m.riemannPoint,m.riemannWheel6].forEach((f,j)=>{const y=f(p,K);if(y===q)s[j]++;else if(j===2&&bad.length<4)bad.push(p+'->'+y);});}
  console.log(`${lo}-${hi} zeros ${String(K).padStart(5)} (gamma <= ${frac.toFixed(2)} pi*${hi}): step ${s[0]}/${tot}  odd ${s[1]}/${tot}  6k±1 ${s[2]}/${tot} ${bad.join(' ')}`);}}
let e=0,t=0;for(let n=5;n<=9000;n++){if(n%6!==1&&n%6!==5)continue;t++;if((m.lambdaHat6(n,10000)>0.75*Math.log(n))!==isP(n)){e++;if(e<8)console.log('miss',n,(m.lambdaHat6(n,10000)/Math.log(n)).toFixed(2));}}
console.log('6k±1 detector, all candidates 5..9000 with 10000 zeros: errors',e,'of',t);
