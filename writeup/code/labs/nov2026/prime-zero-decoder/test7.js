const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const grab=name=>{const i=js.indexOf('function '+name+'(');let d=0,j=js.indexOf('{',i);for(let k=j;k<js.length;k++){if(js[k]==='{')d++;if(js[k]==='}'){d--;if(!d)return js.slice(i,k+1);}}};
const m=new Function(grab('jacobi')+grab('leastWitness')+';return {leastWitness,jacobi};')();
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
let tot=0,bad=0,none=0,next=0;const t=Date.now();
for(const [a,b] of [[2,3000],[50000,50300],[199000,199200]])for(let p=a;p<=b;p++){if(!isP(p))continue;for(const k of [1,2,3,7,16]){const y=m.leastWitness(p,k);tot++;if(y===null){none++;continue;}if(!isP(y)){bad++;console.log('COMPOSITE',p,k,y);}let q=p+1;while(!isP(q))q++;if(y===q)next++;}}
console.log(`trials ${tot}: composite outputs ${bad}, no output ${none}, equal to the next prime ${next} (${(100*next/tot).toFixed(0)}%)  [${Date.now()-t} ms]`);
