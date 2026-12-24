import numpy as np, math
pooled=np.array([[-0.378,0.067],[-0.474,0.049],[-0.268,0.061],[-0.244,0.063],[-0.126,0.058],[-0.234,0.045],[-0.290,0.037],[-0.111,0.043],
[0.017,0.042],[-0.101,0.033],[-0.019,0.031],[0.040,0.029],[0.093,0.027],[-0.012,0.022],[-0.005,0.019],[0.066,0.019],[-0.113,0.013],[-0.103,0.012],
[0.009,0.011],[0.023,0.011],[-0.020,0.009],[0.053,0.008],[0.044,0.007],[-0.022,0.006]])
c1=np.load('c1.npz'); c2=np.load('c2.npz'); rb=c1['rb']
print('bin                pooled          C1 [4000,8000)   pull   C2 [16000,24000)  pull')
chi=[0,0]
for b in range(24):
    row='[%6.3f,%6.3f) %+.3f+-%.3f'%(rb[b],rb[b+1],pooled[b,0],pooled[b,1])
    for i,c in enumerate((c1,c2)):
        pull=(c['V'][b]-pooled[b,0])/math.sqrt(c['se'][b]**2+pooled[b,1]**2); chi[i]+=pull**2
        row+='  %+.3f+-%.3f %+5.1f'%(c['V'][b],c['se'][b],pull)
    print(row)
print('(A) chi2/24: C1 %.2f  C2 %.2f'%(chi[0]/24,chi[1]/24))
for name,c in (('C1',c1),('C2',c2)):
    Vb=c['Vb']; V=c['V']
    for lab,bins in (('dip 1.174-1.954',(16,17)),('excess 4.194-6.977',(21,22))):
        comb=V[list(bins)].mean(); se=Vb[:,list(bins)].mean(1).std()
        print('%s %s: %+.4f +- %.4f  (%.1f s.e.)'%(name,lab,comb,se,comb/se))
# (D) control in k/M bins: compare C1 vs C2 over bins both populated
Vk1,s1,n1=c1['Vk'],c1['sek'],c1['cntk']; Vk2,s2,n2=c2['Vk'],c2['sek'],c2['cntk']
m=(n1>0)&(n2>0); ch=((Vk1-Vk2)**2/(s1**2+s2**2))[m]
print('(D) k/M control: common bins %d, chi2/dof %.2f'%(m.sum(),ch.mean()))
# same in r bins: C1 vs C2 directly
chr_=((c1['V']-c2['V'])**2/(c1['se']**2+c2['se']**2)).mean(); print('C1 vs C2 in r bins: chi2/24 %.2f'%chr_)
# k mod 4 split
print('k mod 4 split (C2): bin, k=1 mod 4, k=3 mod 4')
for b in range(12,24): print('[%6.3f,%6.3f) %+.3f %+.3f'%(rb[b],rb[b+1],c2['V4'][0,b],c2['V4'][1,b]))
