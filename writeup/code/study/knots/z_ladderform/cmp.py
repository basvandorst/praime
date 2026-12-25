import json, sys
K='/home/bas/praime/writeup/code/study/knots/'
tag=sys.argv[1]; xc=sys.argv[2]
f=json.load(open(f'form_{tag}.json')); l=json.load(open(K+f'z_paircorr/ladder_{tag}.json'))
try: m=json.load(open(K+f'z_zero/zero_{tag}_meas.json'))
except: m=None
import glob
LEV=[7,11,13,17,19,23,31,43,59,79,113,199,499]
for key in f:
    fo=f[key]['own_sm']; lo=l[key]['own_sm']
    print(key, 'model/meas at z=7,11,13,17,19,23,31,59,113,499:', ' '.join('%.3f'%(fo[i]/lo[i]) for i in [0,1,2,3,4,5,6,8,10,12]), '| model7 %.4f meas7 %.4f'%(fo[0],lo[0]))
    r_mod=[fo[i]/fo[0] for i in range(13)]; r_me=[lo[i]/lo[0] for i in range(13)]
    print('   ladder ratio z/7 model:', ' '.join('%.3f'%x for x in r_mod[1:]), '| inf %.3f'%(f[key]['own_sm_inf']/fo[0]))
    print('   ladder ratio z/7 meas :', ' '.join('%.3f'%x for x in r_me[1:]), '| prime %s'%( '%.3f'%(m[key]['own_sm']/lo[0]) if m and key in m and 'own_sm' in m[key] else '-'), ' prime own_sm', ('%.4f'%m[key]['own_sm']) if m and key in m and 'own_sm' in m[key] else '-')
