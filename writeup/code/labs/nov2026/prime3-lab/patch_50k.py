import sys
f=sys.argv[1]
s=open(f,encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:70])
    s=s.replace(a,b)
rep('const NX=5000,NG=48700,PF=new Uint8Array(NG+1),PRL=[];for(let k=2;k<=NG;k++){PF[k]=isP(k)?1:0;if(PF[k])PRL.push(k);}','const NX=50000,NG=612000,PF=new Uint8Array(NG+1).fill(1),PRL=[];PF[0]=0;PF[1]=0;for(let k=2;k<=NG;k++)if(PF[k]){PRL.push(k);for(let j=k*k;j<=NG;j+=k)PF[j]=0;}')
rep('for(let k=3;k<=NG;k++)TWF[k]=PF[k]&&(isP(k-2)||isP(k+2))?1:0;','for(let k=3;k<=NG;k++)TWF[k]=PF[k]&&(PF[k-2]||(k+2<=NG?PF[k+2]:isP(k+2)))?1:0;')
rep('const SQD=[null];for(let k=1;k<=NX;k++){let l=[[1,1]],m=k;','const SQD=[null];function sqdOf(k){let l=[[1,1]],m=k;')
rep('if(m>1)l=l.concat(l.map(x=>[x[0]*m,-x[1]]));SQD.push(l);}','if(m>1)l=l.concat(l.map(x=>[x[0]*m,-x[1]]));return l;}')
rep('function cop(k,r){let c=0;for(const x of SQD[k])c+=','function cop(k,r){let c=0;for(const x of SQD[k]||(SQD[k]=sqdOf(k)))c+=')
rep('C=new Int32Array(n),pr=new Uint8Array(N+3)','C=new Float64Array(n),pr=new Uint8Array(N+3)')
rep('if(F.cT!==t){const C=new Int32Array(n);','if(F.cT!==t){const C=new Float64Array(n);')
rep('<input id="countNum" type="number" min="2" max="5000" value="30"','<input id="countNum" type="number" min="2" max="50000" value="30"')
rep('<input id="count" type="range" min="0" max="1000" step="1" value="126"','<input id="count" type="range" min="0" max="1000" step="1" value="50"')
rep('as many as you set (up to 5,000)','as many as you set (up to 50,000)')
open(f,'w',encoding='utf-8').write(s)
