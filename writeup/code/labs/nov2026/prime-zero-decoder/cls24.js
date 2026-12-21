const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
globalThis.CLS={sig:0.01,tap:true,m24:{f:1,ns:48,sp:6,J:30,look:8,tree:1,P:1500}};
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannMod24,m24States};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=3000;m.zetaZeros(K);let seed=Number(process.env.SEED||42);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const cfgs=JSON.parse(process.argv[3]),fs2=process.argv[4].split(',').map(Number);
const starts=[];for(let i=0;i<Number(process.env.NC||30);i++)starts.push(Math.floor(Number(process.env.LO||4000)+rnd()*(Number(process.env.HI||40000)-Number(process.env.LO||4000))));
for(const [name,o] of cfgs){let out=name.padEnd(40);const t=Date.now();
 for(const f of fs2){Object.assign(globalThis.CLS,{sig:0.01,tap:true},o.top||{});Object.assign(globalThis.CLS.m24,{f:1,ns:64,sp:12,J:40,look:10,tree:1,P:3000},o,{f});let bad=0,cb=0;
  for(const S of starts){m.m24States.clear();let b0=bad;for(let p=S;p<=S+600;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(m.riemannMod24(p,S,K)!==q)bad++;}if(bad>b0)cb++;}
  out+=`  x${f}: ${bad} (${cb})`;}
 console.log(out+`  [${((Date.now()-t)/1000).toFixed(0)}s]`);}
