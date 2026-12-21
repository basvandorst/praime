const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const R=(a,b)=>{if(!js.includes(a))throw new Error(a);js=js.replace(a,b);};
R(":linear?0.13*Math.PI:",":linear?globalThis.OM*Math.PI:");R("const U=6,fut=[c]","const U=globalThis.UU,fut=[c]");R("for(let d=1;d<=16;d++){const x=c-d;","for(let d=1;d<=globalThis.NS;d++){const x=c-d*globalThis.SP;");
R("M[j][j]+=0.03;","M[j][j]+=globalThis.RG;");R("for(let i=0;i<10;i++){cc++;","for(let i=0;i<globalThis.LK;i++){cc++;");R("if(Math.abs(q-0.5)<0.2)","if(Math.abs(q-0.5)<globalThis.WN)");
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);let seed=2024;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[26654,49518,49695];for(let i=0;i<27;i++)starts.push(Math.floor(1000+rnd()*110000));
const run=(S,C,depth)=>{m.decStates.clear();let bad=0;for(let p=S;p<=S+C;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,depth,true)!==q)bad++;}return bad;};
const cfgs=[[4,6,16,1,0.03,10,0.2],[4,6,24,1,0.03,10,0.2],[4,8,24,1,0.03,10,0.2],[4,8,32,1,0.03,10,0.2],[4,6,16,1,0.01,10,0.2],[4,6,16,1,0.1,10,0.2],[4,6,16,1,0.03,16,0.2],[4,6,16,1,0.03,16,0.3],[4,6,16,2,0.03,10,0.2],[4,10,32,1,0.03,14,0.25],[5,6,16,1,0.03,10,0.2],[5,8,24,1,0.03,14,0.25],[3,6,16,1,0.03,10,0.2]];
for(const [depth,UU,NS,SP,RG,LK,WN] of cfgs){Object.assign(globalThis,{UU,NS,SP,RG,LK,WN});let out=`depth ${depth} unknowns ${UU} samples ${NS} spacing ${SP} ridge ${RG} look ${LK} window ${WN}:`;
 for(const om of [0.12,0.11,0.1]){globalThis.OM=om;let B=0,C=0;for(const S of starts){const r=run(S,500,depth);B+=r;if(r)C++;}out+=`  ${om}: ${B} wrong (${C} circles)`;}console.log(out);}
