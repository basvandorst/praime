const fs=require('fs'),vm=require('vm');
const html=fs.readFileSync('$LIVE_SITE/public/prime.html','utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const vals={limit:'100',limitNum:'100',start:'1',parameter:'2',overflow:'wrap',zeros:'575',indicator:'prime',nearMinus:'0',nearPlus:'0',sourceMode:'primes',lineFilter:'all',experiment:'fib-mod',atlasWin:'1',chainMax:'50',chainStop:'repeat',direction:'both'};
const mk=id=>{const base=function(){};const st={value:vals[id]??'',checked:false,hidden:false,textContent:'',innerHTML:'',style:{},dataset:{},classList:{add(){},remove(){},toggle(){},contains(){return false}},children:[]};
 return new Proxy(base,{get(t,k){if(k in st)return st[k];if(k===Symbol.toPrimitive)return()=>0;if(k==='length')return 0;return mk('_');},set(t,k,v){st[k]=v;return true;},apply(){return mk('_');},construct(){return mk('_');}});};
const els={};const doc={getElementById:id=>els[id]||(els[id]=mk(id)),querySelectorAll:()=>[],querySelector:()=>mk('_'),createElementNS:()=>mk('_'),createElement:()=>mk('_'),body:mk('_'),title:''};
const ctx={document:doc,window:{addEventListener(){}},performance,setTimeout:()=>0,console,URL:{},Blob:function(){},BigInt,Math,Number,String,Map,Set,Float64Array,Uint8Array,Uint32Array,Int8Array,Array,Object,JSON,Symbol,Proxy,Error,Infinity,NaN,parseInt,parseFloat,isFinite};
vm.createContext(ctx);
try{vm.runInContext(js.replace(/^"use strict";/,'').replace('applyDefaults();\nrender();','')+'\n;globalThis.__api={transform,experiments,prime,primesInRange};',ctx,{timeout:60000});}catch(e){console.log('load error:',e.message.slice(0,200));process.exit(1);}
const {transform,experiments,prime,primesInRange}=ctx.__api;
const smallP=[];for(let q=2;q<=100;q++)if(prime(q))smallP.push(q);let MERT=1;for(const q of smallP)MERT*=1-1/q;
const rough=y=>{for(const q of smallP)if(y%q===0)return y===q;return true;};
const gcd30=y=>y%2&&y%3&&y%5;
const mode=process.argv[2]||'wrap',scales=(process.argv[3]||'10000,100000,1000000').split(',').map(Number),C=1000,NW=Number(process.argv[4]||12);
const SKIP=new Set(['riemann-next','riemann-point','riemann-wheel6','riemann-decode','riemann-decode-sieve','riemann-recursion','golomb','least-witness']);
els.overflow=mk('overflow');vals.overflow=mode;els.overflow.value=mode;
const out=[];const t0=Date.now();
for(const [name,rule,code] of experiments){
 if(SKIP.has(code))continue;
 const usesK=/\bk\b/.test(rule);
 for(const k of (usesK?[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]:[2])){
  for(const S0 of scales){
   let n=0,hit=0,e30=0,nr=0,hitr=0,ed=0;const seenAll=new Set();let arrows=0;
   for(let w=0;w<NW;w++){const S=S0+w*C,N=S+C-1;
     for(const p of primesInRange(S,N)){let y;try{y=transform(p,code,k,N,S,C);}catch(e){y=null;}
       if(y===null||y===p)continue;arrows++;if(seenAll.has(y))continue;seenAll.add(y);
       n++;const pr=prime(y);hit+=pr;const ly=Math.log(Math.max(y,3));
       if(gcd30(y))e30+=3.75/ly;
       if(y>10000&&rough(y)){nr++;hitr+=pr;ed+=1/(ly*MERT);}
     }}
   if(n<60)continue;
   const z30=(hit-e30)/Math.sqrt(Math.max(e30*(1-e30/n),1e-9)),zd=nr>=40?(hitr-ed)/Math.sqrt(Math.max(ed*(1-ed/nr),1e-9)):0;
   out.push({name,code,k:usesK?k:'-',S0,arrows,n,hit,e30:+e30.toFixed(1),z30:+z30.toFixed(1),nr,hitr,ed:+ed.toFixed(1),zd:+zd.toFixed(1)});
  }
 }
}
fs.writeFileSync(process.argv[5]||'/dev/null',JSON.stringify(out));
console.log(`mode ${mode}: ${out.length} rows in ${Date.now()-t0} ms`);
const top=out.filter(r=>Math.abs(r.zd)>=4).sort((a,b)=>Math.abs(b.zd)-Math.abs(a.zd)).slice(0,40);
console.log('rows with |deep sd| >= 4:',out.filter(r=>Math.abs(r.zd)>=4).length);
for(const r of top)console.log(`${r.name.slice(0,34).padEnd(34)} k=${String(r.k).padStart(2)} start ${String(r.S0).padStart(7)} distinct ${String(r.n).padStart(5)}/${r.arrows} hits ${String(r.hit).padStart(4)} | rough ${String(r.nr).padStart(4)} hits ${String(r.hitr).padStart(4)} expected ${String(r.ed).padStart(6)} deep sd ${r.zd}  (mod-30 sd ${r.z30})`);
