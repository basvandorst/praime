const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace(":linear?0.12*Math.PI:",":linear?globalThis.OM*Math.PI:");if(!js.includes("globalThis.OM"))throw 1;
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const K=Number(process.argv[3]),G=m.zetaZeros(K);let seed=2024;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const run=(S,C)=>{m.decStates.clear();let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,K,4,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
for(const om of [0.12,0.125,0.13]){globalThis.OM=om;const r=run(26654,700);console.log(`S=26654 at ${om}: ${r[0]} wrong of ${r[1]} ${r[2]}`);}
seed=2024;const starts=[];for(let i=0;i<150;i++)starts.push(Math.floor(1000+rnd()*(G[K-1]/(0.13*Math.PI)-2500)));
for(const om of [0.12,0.125,0.13]){globalThis.OM=om;let B=0,T=0,C=0,w=[];for(const S of starts){const r=run(S,500);B+=r[0];T+=r[1];if(r[0]){C++;w.push(S);}}console.log(`150 random circles 1000-${Math.floor(G[K-1]/(0.13*Math.PI))} at ${om}: ${B} wrong of ${T} in ${C} circles ${w.slice(0,6)}`);}
