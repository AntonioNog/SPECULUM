"""Finite checks for the spectral identity and the two budgets. Requires NumPy."""
import numpy as np
from speculum_qualtran import costs
rng=np.random.default_rng(20261214)
for M in range(2,18):
    for trial in range(100):
        labels=rng.integers(0,1+trial%5,M)
        L=labels[:,None]==labels[None,:]
        V=rng.normal(size=(M,4))+1j*rng.normal(size=(M,4))
        V/=np.linalg.norm(V,axis=1,keepdims=True)
        G=V@V.conj().T
        rho=L*G/M
        P=np.ones_like(rho)/M
        ev=np.linalg.eigvalsh(P-rho)
        loss=1-rho.real.sum()/M
        eta=(M*M-L.sum())/(M*(M-1))
        gamma=G.real.min()
        E=min(1,(M-1)/M*(1-(1-eta)*gamma))
        assert abs(abs(ev).sum()-2*ev[-1])<1e-10
        assert loss<=ev[-1]+1e-10 and ev[-1]**2<=loss+1e-10 and loss<=E+1e-10
        m=np.unique(labels,return_counts=True)[1]
        assert 1-loss>=sum(m*np.maximum(0,1+(m-1)*gamma))/M**2-1e-10
print('1600 finite Gram tests OK')
n=2048
C=costs(n)[1]
def rho(c,C):
    m,r=divmod(n,c)
    q=lambda h:4*max(0,h-1)*2**h
    return 2*((m+int(r!=0))*2*C+m*q(c)+q(r))/(8*n**3)
print('base, c=6, target c=6',rho(1,C),rho(6,C),rho(6,250*n*n))
