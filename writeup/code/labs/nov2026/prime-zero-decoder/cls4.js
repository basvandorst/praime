const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
const DEF={f:0.6,ns:96,J:30,look:10,tree:1,P:1000};globalThis.CLS={sig:0.01,tap:true,m24:{f:0.6,ns:64,sp:12,J:40,look:10,tree:1,P:3000},m840:{f:1,ns:48,sp:420,J:30,look:8,tree:1},m4:Object.assign({},DEF)};
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannClass,clsStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=20000;m.zetaZeros(K);let seed=Number(process.env.SEED||42);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const fs2=process.argv[3].split(',').map(Number),lo=Number(process.argv[4]),hi=Number(process.argv[5]),nC=Number(process.argv[6]||30);
const starts=[];for(let i=0;i<nC;i++)starts.push(Math.floor(lo+rnd()*(hi-lo)));let out=`135, n ${lo}-${hi}:`;const t=Date.now();
for(const f of fs2){Object.assign(globalThis.CLS.m4,DEF,{f});let bad=0,cb=0;for(const S of starts){m.clsStates.clear();let b0=bad;for(let p=S;p<=S+400;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(m.riemannClass(p,S,K)!==q)bad++;}if(bad>b0)cb++;}out+=`  x${f}: ${bad} (${cb})`;}
console.log(out+`  [${((Date.now()-t)/1000).toFixed(0)}s]`);
