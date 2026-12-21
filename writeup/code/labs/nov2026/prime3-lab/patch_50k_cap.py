import sys
f=sys.argv[1]; caps=sys.argv[2]
s=open(f,encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:70])
    s=s.replace(a,b)
rep('function setN(n,fromSlider){S.N=Math.max(2,Math.min(NX,Math.round(n)||30));','const NCAP={'+caps+'};function nmax(){return NCAP[S.ui]||NX;}\nfunction setN(n,fromSlider){S.N=Math.max(2,Math.min(nmax(),Math.round(n)||30));$("countNum").max=nmax();')
rep('$("count").value=Math.round(1000*Math.pow((S.N-2)/(NX-2),1/2.5));}','$("count").value=Math.round(1000*Math.pow((S.N-2)/(nmax()-2),1/2.5));}')
rep('setN(2+(NX-2)*Math.pow(Number(e.target.value)/1000,2.5),true);fresh();','setN(2+(nmax()-2)*Math.pow(Number(e.target.value)/1000,2.5),true);fresh();')
rep('$("variant").addEventListener("change",e=>{setMachine(e.target.value);fresh();});','$("variant").addEventListener("change",e=>{setMachine(e.target.value);setN(S.N);fresh();});')
open(f,'w',encoding='utf-8').write(s)
