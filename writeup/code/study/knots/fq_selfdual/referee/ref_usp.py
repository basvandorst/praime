# Referee: E_USp(2G)[(tr U^n)^2] by Weyl integration on a grid (G=1,2,3), plus Monte Carlo for G=2,3 via random symplectic matrices.
import numpy as np, itertools
def weyl(G,n,N=400):
    th=(np.arange(N)+0.5)*np.pi/N
    grids=np.meshgrid(*([th]*G),indexing='ij')
    dens=np.ones_like(grids[0])
    for i in range(G):
        dens*=np.sin(grids[i])**2
        for j in range(i+1,G): dens*=(np.cos(grids[i])-np.cos(grids[j]))**2
    dens/=dens.sum()
    tr=sum(2*np.cos(n*g) for g in grids)
    return (dens*tr**2).sum()
for G in (1,2,3):
    N=600 if G<3 else 160
    print('G=%d:'%G, ' '.join('n=%d:%.4f'%(n,weyl(G,n,N)) for n in range(1,2*G+4)))
# Monte Carlo USp(4): random quaternionic unitary via QR of complex Gaussian with J-symmetry
rng=np.random.default_rng(1)
def haar_usp(G):
    # Haar on USp(2G) by QR of a random quaternion matrix (Mezzadri): build complex 2Gx2G with Z = [[A,B],[-conj(B),conj(A)]]
    A=rng.normal(size=(G,G))+1j*rng.normal(size=(G,G)); B=rng.normal(size=(G,G))+1j*rng.normal(size=(G,G))
    Z=np.block([[A,B],[-B.conj(),A.conj()]])
    Q,R=np.linalg.qr(Z); d=np.diag(R); Q=Q*(d/abs(d))
    return Q
for G in (2,3):
    M=40000; acc={n:0.0 for n in range(2*G-1,2*G+3)}
    for _ in range(M):
        ev=np.linalg.eigvals(haar_usp(G))
        for n in acc: acc[n]+=np.real(np.sum(ev**n))**2
    print('MC G=%d (%d samples):'%(G,M), ' '.join('n=%d:%.3f'%(n,acc[n]/M) for n in acc), ' (sd ~ %.3f)'%(np.sqrt(2*(2*G)**2/M)))
