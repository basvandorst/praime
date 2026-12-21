const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const R=(a,b)=>{if(!js.includes(a))throw new Error(a);js=js.replace(a,b);};
R(":linear?0.13*Math.PI:",":linear?globalThis.OM*Math.PI:");R("const U=6,fut=[c]","const U=8,fut=[c]");R("for(let d=1;d<=16;d++){const x=c-d;","for(let d=1;d<=32;d++){const x=c-d;");
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const K=Number(process.argv[3]),lo=Number(process.argv[4]),nC=Number(process.argv[5]),G=m.zetaZeros(K);let seed=Number(process.argv[6]||555);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const top=Math.floor(G[K-1]/(0.12*Math.PI))-700;const starts=[];for(let i=0;i<nC;i++)starts.push(Math.floor(lo+rnd()*(top-lo)));
const run=(S,C)=>{m.decStates.clear();let bad=0,tot=0;for(let p=S;p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,4,true)!==q)bad++;}return [bad,tot];};
for(const om of [0.12,0.115]){globalThis.OM=om;let B=0,T=0,C=0,w=[];const t=Date.now();for(const S of starts){const r=run(S,500);B+=r[0];T+=r[1];if(r[0]){C++;w.push(S);}}console.log(`${nC} random circles ${lo}-${top} at ${om}: ${B} wrong of ${T} in ${C} circles ${w.slice(0,5)} [${Date.now()-t} ms]`);}
