import json, numpy as np, cypari2, sys, math
sys.path.insert(0,'/home/bas/praime/writeup/code/study')
S='/home/bas/.claude/jobs/984f6317/tmp/r227'
pari=cypari2.Pari(); pari.allocatemem(200*10**6)
q,a=19,7; ainv=pow(a,-1,q)
zp=[float(v) for v in pari(f'lfunzeros(lfuncreate(Mod({a},{q})),300,32)')]
zm=[-float(v) for v in pari(f'lfunzeros(lfuncreate(Mod({ainv},{q})),300,32)')]
new=np.array(sorted(zm+zp))
with open(S+'/posthoc_obj05.txt','w') as f:
    f.write('# T 300\n'); [f.write(repr(float(v))+'\n') for v in new]
import r227, r227_rec as R
key=json.load(open(S+'/key/key.json'))['obj05.txt']
rec=R.reconstruct(S+'/posthoc_obj05.txt')
c=r227.compare(rec,key)
print('repaired list:',len(new),'zeros; class',rec['cls'],'N_est',rec['conductor_est'],'rms',rec['structure'][0]['rms'],'flags',rec['flags'],'claimed',c['n_claimed'],'wrong',c['wrong'],'P_rec',c['P_rec'],'chi2_inf',c['chi2_inf'],'max z',c['max_z_inf'],'ok_struct',c['ok_struct'])
json.dump(dict(zeros=len(new),cls=rec['cls'],N_est=rec['conductor_est'],structure_rms=rec['structure'][0]['rms'],flags=rec['flags'],missing=[-195.63402,-195.58113],**c),open('/home/bas/praime/writeup/data/study/r227_posthoc.json','w'),indent=1)
# Delta: where is the largest z
key=json.load(open(S+'/key/key.json'))['obj13.txt']; rec=json.load(open(S+'/rec/obj13.json'))
out=[]
for e in rec['lam']:
    if str(e['p']) in key['ap'] and e['first_sd']<0.5*math.log(e['p'])*(1 if e['k']==1 else 1.5):
        t=r227.lam_truth(key,e['n'],e['p'],e['k']).real
        out.append((abs(e['first'][0]-t)/e['first_sd'],e['n'],e['first'][0]-t,e['first_sd']))
out.sort(reverse=True); print('Delta largest z:',[(round(z,2),n,'%.2e'%d,'%.2e'%s) for z,n,d,s in out[:6]])
print('Delta claims', {p:(v['value']) for p,v in rec['claims'].items()})
