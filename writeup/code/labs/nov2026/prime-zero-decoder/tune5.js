const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);const G=new Function('$',src0+';return zetaZeros(10000);')($).slice();
function build(ed){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=');
 for(const [x,y] of ed){if(!src.includes(x))throw new Error('missing '+x);src=src.replace(x,y);}return new Function('$',src+';return {riemannDecode};')($);}
function run(m,S,N){let bad=[],tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,10000,1,true)!==q)bad.push(p);}return `${bad.length}/${tot}${bad.length?' (first '+bad[0]+')':''}`;}
for(const cfg of process.argv.slice(3)){const [L,U,lam,band]=cfg.split(',');const top=Math.floor(G[9999]/(band*Math.PI))-80;
 const ed=[['const U=6,fut','const U='+U+',fut'],['for(let d=1;d<=16;d++)','for(let d=1;d<='+L+';d++)'],['M[j][j]+=0.03','M[j][j]+='+lam],['st.keep=linear?24:','st.keep=linear?'+(Number(L)+8)+':'],['om:depth===1?0.2*Math.PI:','om:depth===1?'+band+'*Math.PI:']];
 const m=build(ed);const t=Date.now();const cuts=[600,3000,8000,14000,top].filter((v,i,arr)=>i===0||v>arr[i-1]);
 let out=[];for(let i=0;i+1<cuts.length;i++)out.push(`${cuts[i]}-${cuts[i+1]}: ${run(m,cuts[i],cuts[i+1])}`);
 console.log(`band ${band}π, samples n−1…n−${L}, ${U} unknowns, ridge ${lam}: ${out.join(' | ')}  [${Date.now()-t} ms]`);}
