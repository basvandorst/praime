const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);const G=new Function('$',src0+';return zetaZeros(10000);')($).slice();
function build(ed){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=');
 for(const [x,y] of ed){if(!src.includes(x))throw new Error('missing '+x.slice(0,40));src=src.replace(x,y);}return new Function('$',src+';globalThis.__fb=0;return {riemannDecode};')($);}
function run(m,S,N){let bad=[],tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,10000,1,true)!==q)bad.push(p);}return `${bad.length}/${tot}${bad.length?' (first '+bad[0]+')':''}`;}
for(const cfg of process.argv.slice(3)){const [band,lo,hi,low600]=cfg.split(',');const top=Math.floor(G[9999]/(band*Math.PI))-80;
 const ed=[['om:depth===1?0.2*Math.PI:','om:depth===1?'+band+'*Math.PI:'],
  [' decCommit(st,c,st.mu+v[0]>0.5*Math.log(c)?Math.log(c):0);\n}',' const q=(st.mu+v[0])/Math.log(c);if(q>'+lo+'&&q<'+hi+'){globalThis.__fb++;return false;}\n decCommit(st,c,q>0.5?Math.log(c):0);return true;\n}'],
  ['if(st.linear){decStepLinear(st,c);return;}','if(st.linear&&decStepLinear(st,c))return;']];
 if(low600)ed.push(['st.linear&&x<600?0.25*Math.PI:st.om','st.linear&&x<'+low600+'?0.25*Math.PI:st.om']);
 const m=build(ed);const t=Date.now();globalThis.__fb=0;const cuts=[100,600,3000,8000,14000,top];
 let out=[];for(let i=0;i+1<cuts.length;i++)out.push(`${cuts[i]}-${cuts[i+1]}: ${run(m,cuts[i],cuts[i+1])}`);
 console.log(`band ${band}π, search when a/ln n is in (${lo}, ${hi}): ${out.join(' | ')}  fallbacks ${globalThis.__fb}  [${Date.now()-t} ms]`);}
