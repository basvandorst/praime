const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);
const G=new Function('$',src0+';return zetaZeros(2000);')($).slice();
function build(edits){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=');
 for(const [x,y] of edits){if(!src.includes(x))throw new Error('missing '+x);src=src.replace(x,y);}
 return new Function('$',src+';return {riemannDecode};')($);}
function reach(m,K,lim=9000){let p=1;while(p<lim){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K)!==q)return q;p=q;}return lim;}
const Ks=[50,100,200,300,500,700,1000,1500];
function evalCfg(label,edits){const m=build(edits);const r=Ks.map(K=>reach(m,K));const score=r.reduce((s,v,i)=>s+v/G[Ks[i]-1],0)/Ks.length;
 console.log(label.padEnd(44)+' mean n/gamma '+score.toFixed(2)+'   '+r.join(' '));return score;}
const E={J:v=>['DEC_J=12','DEC_J='+v],P:v=>['DEC_P=500','DEC_P='+v],D:v=>['DEC_DECAY=0.25','DEC_DECAY='+v],
 lead:v=>['Math.max(3,c-3)','Math.max(3,c-'+v+')'],half:()=>['x<=c+2*(J-1);x++)xs.push(x)','x<=c+2*(J-1);x+=0.5)xs.push(x)']};
E.cap=()=>['w.push(Math.exp(-DEC_DECAY*(x-c)))','w.push(Math.exp(-DEC_DECAY*Math.max(0,x-c)))'];
E.prune=v=>['if(x<c-8)st.D.delete(x)','if(x<c-'+(v+8)+')st.D.delete(x)'];
const grid=process.argv.slice(3).map(s=>s.split(','));
for(const g of grid){const [l,j,cap,d]=g;const ed=[E.lead(l),E.prune(+l)];if(j!=='12')ed.push(E.J(j));if(cap==='1')ed.push(E.cap());if(d&&d!=='0.25')ed.push(E.D(d));evalCfg(`lead ${l} J ${j} cap ${cap} decay ${d||0.25}`,ed);}
