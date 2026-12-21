const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const grab=name=>{const i=js.indexOf('function '+name+'(');let d=0,j=js.indexOf('{',i);for(let k=j;k<js.length;k++){if(js[k]==='{')d++;if(js[k]==='}'){d--;if(!d)return js.slice(i,k+1);}}};
const m=new Function(grab('prime')+'const golombCache=new Map();let golombPrimes=[2];'+grab('golombNext')+';return {golombNext,prime};')();
let bad=0,tot=0,t=Date.now();for(let p=1;p<=1500;p++){if(p>1&&!m.prime(p))continue;let q=p+1;while(!m.prime(q))q++;tot++;if(m.golombNext(p)!==q){bad++;console.log('wrong',p,m.golombNext(p),q);}}
console.log(`page code: ${tot} starts up to 1500, wrong ${bad}, ${Date.now()-t} ms; beyond the limit: ${m.golombNext(1511)}`);
