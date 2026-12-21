const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannAuto,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;let seed=4242;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const run=(S,C)=>{let bad=0,tot=0;for(let p=S;p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,1,true)!==q)bad++;if(m.riemannAuto(p,S,K)!==q)bad++;}return [bad,tot];};
let B=0,T=0;for(const S of [49000,49500,49900,49990,50000,50010])  {const r=run(S,1500);B+=r[0];T+=r[1];}console.log(`circles across 50,000: ${B} wrong of ${T}`);
B=0;T=0;for(let i=0;i<40;i++){const S=Math.floor(50000+rnd()*1218000);const r=run(S,600);B+=r[0];T+=r[1];}console.log(`40 fresh random circles 50,000-1,268,000: ${B} wrong of ${T}`);
const r=run(1269000,400);console.log(`top circle 1,269,000-1,269,400: ${r[0]} wrong of ${r[1]}; height needed ${(0.15*Math.PI*1269440).toFixed(0)} of ${G[K-1].toFixed(0)}`);
