const fs=require('fs');
const html=fs.readFileSync(process.env.PAGE||'new_prime_cw.html','utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
const BASE={m24:{f:0.6,ns:64,sp:12,J:40,look:10,tree:1,P:3000},m840:{f:1,ns:48,sp:420,J:30,look:8,tree:1},m4:{f:0.6,ns:96,J:30,look:10,tree:1,P:1000,sp:1}};
globalThis.CLS={sig:0.01,tap:true,m24:{},m840:{},m4:{}};
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannMod24,riemannMod840,riemannClass,m24States,m840States,clsStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const which=process.argv[2],cfgs=JSON.parse(process.argv[3]),fs2=process.argv[4].split(',').map(Number),lo=Number(process.argv[5]),hi=Number(process.argv[6]),nC=Number(process.argv[7]||30),len=Number(process.env.LEN||400);
const K=which==='m840'?200:Number(process.env.K||60000);m.zetaZeros(K);
let seed=Number(process.env.SEED||42);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[];for(let i=0;i<nC;i++)starts.push(Math.floor(lo+rnd()*(hi-lo)));
const fn=which==='m24'?m.riemannMod24:which==='m840'?m.riemannMod840:m.riemannClass,states=which==='m24'?m.m24States:which==='m840'?m.m840States:m.clsStates;
for(const [name,o] of cfgs){let out=name.padEnd(30);const t=Date.now();
 for(const f of fs2){for(const k of Object.keys(CLS[which]))delete CLS[which][k];Object.assign(CLS[which],BASE[which],o,{f});let bad=0,cb=0;
  for(const S of starts){states.clear();let b0=bad;for(let p=S;p<=S+len;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(fn(p,S,K)!==q)bad++;}if(bad>b0){cb++;if(process.env.SHOW)console.log("  fail",S,bad-b0);}}
  out+=`  f ${f}: ${bad} (${cb})`;}
 console.log(out+`  [${((Date.now()-t)/1000).toFixed(0)}s]`);}
