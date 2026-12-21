const B=require('./core.js');const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};const isPow=m=>lamOf(m)>0&&!B.isP(m);const K=60000;B.zeros(K);const {Dec,isP}=B;
let seed=99;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[];for(let i=0;i<40;i++)starts.push(Math.floor(5000+rnd()*100000));
for(const om of [0.13,0.115,0.1,0.085]){
 const rows=[];
 for(const S of starts){const d=new Dec(S,{om:om*Math.PI,look:0});
  for(let c=d.lo;c<=S+300;c++){if(!d.cand(c))continue;if(isPow(c)){d.commit(c,lamOf(c));continue;}const q=d.q(c);const fut=[];for(let m=c;fut.length<8;m++)if(d.cand(m))fut.push(m);
   rows.push({c,q,bits:fut.map(m=>isP(m)?1:0),gap:fut[1]-c});d.commit(c,lamOf(c));}}
 const n=rows.length;let err=0,amb=0;for(const r of rows){if((r.q>0.5)!==(r.bits[0]===1))err++;if(Math.abs(r.q-0.5)<0.2)amb++;}
 console.log(`\nheight ${om}: ${n} decisions with the true past given; raw rule "q > 0.5" wrong ${err} (${(100*err/n).toFixed(2)}%); within 0.2 of the threshold ${amb} (${(100*amb/n).toFixed(1)}%)`);
 console.log(' pattern of (c, next candidate, the one after): count, mean q, lowest q, highest q, wrong');
 for(const pat of ['000','001','010','011','100','101','110','111']){const sel=rows.filter(r=>r.bits.slice(0,3).join('')===pat);if(!sel.length)continue;let s=0,lo=9,hi=-9,w=0;for(const r of sel){s+=r.q;lo=Math.min(lo,r.q);hi=Math.max(hi,r.q);if((r.q>0.5)!==(r.bits[0]===1))w++;}
  console.log(`  ${pat}: ${String(sel.length).padStart(5)}  ${(s/sel.length).toFixed(3)}  ${lo.toFixed(2)}  ${hi.toFixed(2)}  ${w}`);}
 const P=8,X=rows.map(r=>[1,...r.bits]),y=rows.map(r=>r.q),M=[];for(let i=0;i<=P;i++){M.push(new Float64Array(P+2));for(let k=0;k<=P;k++){let s=0;for(const x of X)s+=x[i]*x[k];M[i][k]=s;}let s=0;for(let r=0;r<n;r++)s+=X[r][i]*y[r];M[i][P+1]=s;}
 for(let i=0;i<=P;i++){const p=M[i][i];for(let k=0;k<=P+1;k++)M[i][k]/=p;for(let r=0;r<=P;r++)if(r!==i){const f=M[r][i];for(let k=0;k<=P+1;k++)M[r][k]-=f*M[i][k];}}
 const beta=M.map(r=>r[P+1]);let ss=0,st=0,my=y.reduce((a,b)=>a+b,0)/n;const res=[];for(let r=0;r<n;r++){let p=0;for(let i=0;i<=P;i++)p+=beta[i]*X[r][i];res.push(y[r]-p);ss+=(y[r]-p)**2;st+=(y[r]-my)**2;}
 console.log(` q explained by the truth of c and the next 7 candidates: q ≈ ${beta[0].toFixed(2)} + ${beta.slice(1).map((b,i)=>`${b>=0&&i?'+':''}${b.toFixed(2)}·b${i}`).join(' ')}`);
 console.log(` share of the variance of q explained: ${(100*(1-ss/st)).toFixed(1)}%; what is left has spread ${Math.sqrt(ss/n).toFixed(3)}`);
 for(const g of [2,4,6,8,10]){const sel=rows.filter(r=>r.gap===g);if(sel.length<20)continue;let w=0;for(const r of sel)if((r.q>0.5)!==(r.bits[0]===1))w++;console.log(`  distance to the next candidate ${g}: ${sel.length} decisions, wrong ${(100*w/sel.length).toFixed(2)}%`);}
 const wrong=rows.filter(r=>(r.q>0.5)!==(r.bits[0]===1));console.log(' the wrong ones: c, q, truth pattern of c and next 7, distance to next candidate');for(const r of wrong.slice(0,6))console.log(`   ${r.c}  q=${r.q.toFixed(2)}  ${r.bits.join('')}  ${r.gap}`);
}
