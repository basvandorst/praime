const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lam=m=>isP(m)?Math.log(m):0;
function weights(d,c){const o=d.o,U=o.U,fut=[c];for(let m=c+1;fut.length<U;m++)if(d.cand(m))fut.push(m);const xs=d.xs(c);
 const A=xs.map(([x])=>fut.map(m=>d.R(x,m,o.om)));const M=[];for(let i=0;i<U;i++){M.push(new Float64Array(2*U));for(let k=0;k<U;k++){let s=0;for(let r=0;r<xs.length;r++)s+=A[r][i]*A[r][k];M[i][k]=s;}M[i][i]+=o.ridge;M[i][U+i]=1;}
 for(let i=0;i<U;i++){let piv=i;for(let r=i+1;r<U;r++)if(Math.abs(M[r][i])>Math.abs(M[piv][i]))piv=r;[M[i],M[piv]]=[M[piv],M[i]];const p=M[i][i];for(let k=0;k<2*U;k++)M[i][k]/=p;for(let r=0;r<U;r++)if(r!==i){const f=M[r][i];for(let k=0;k<2*U;k++)M[r][k]-=f*M[i][k];}}
 const g=xs.map((_,r)=>{let s=0;for(let k=0;k<U;k++)s+=M[0][U+k]*A[r][k];return s;});return {g,xs,fut};}
const h=(d,w,m)=>{let s=0;for(let r=0;r<w.xs.length;r++)s+=w.g[r]*d.R(w.xs[r][0],m,d.o.om);return s;};
console.log('A. Response of the estimate at c to one unit placed at candidate c+k (ideal: 1 at k=0, 0 elsewhere). n near 50,000.');
for(const om of [0.2,0.167,0.15,0.13,0.115,0.1,0.085,0.07]){const d=new Dec(50000,{om:om*Math.PI});const c=50051,w=weights(d,c);
 let out=`height ${om}: gain at c ${h(d,w,c).toFixed(2)}; next candidates `,leak2=0,leakIn=0,cnt=0;const L=Math.log(c),p=d.mu/L,varL=p*(1-p)*L*L;
 for(let m=c+1;m<c+600;m++){if(!d.cand(m))continue;cnt++;const v=h(d,w,m);if(cnt<=9)out+=v.toFixed(2)+' ';if(cnt>=w.fut.length)leak2+=v*v*varL;else leakIn+=v*v*varL;}
 let gn=0;for(const v of w.g)gn+=v*v;
 console.log(out+` | noise from the 5 fitted neighbours ${(Math.sqrt(leakIn)/L).toFixed(3)}, from all later candidates ${(Math.sqrt(leak2)/L).toFixed(3)} (in units of ln n; a miss needs 0.5) | weight norm ${Math.sqrt(gn).toFixed(1)}`);}
