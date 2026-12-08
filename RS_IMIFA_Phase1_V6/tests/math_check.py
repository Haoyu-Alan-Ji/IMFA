"""Check the exact Gaussian power integral and path exchange algebra (Python math only)."""
import numpy as np
from numpy.linalg import slogdet, solve
rng=np.random.default_rng(42)
for p,k in [(3,2),(20,4),(60,8)]:
 L=rng.normal(size=(p,k))*.75
 psi=rng.uniform(.5,2,size=p)
 x=rng.normal(size=p)
 for beta in [0.05,0.2,0.4,0.7,1.0]:
  C=np.eye(k)+beta*L.T @ ((1/psi)[:,None]*L)
  b=L.T@(x/psi)
  a1=-.5*(beta*p*np.log(2*np.pi)+beta*np.log(psi).sum()+slogdet(C)[1]+beta*np.sum(x*x/psi)-beta**2 * (b@solve(C,b)))
  S=L@L.T+np.diag(psi/beta)
  constant=.5*((1-beta)*(p*np.log(2*np.pi)+np.log(psi).sum())-p*np.log(beta))
  a2=constant-.5*(p*np.log(2*np.pi)+slogdet(S)[1]+x@solve(S,x))
  assert abs(a1-a2)<1e-9,(p,k,beta,a1,a2)
for level in [1,2,5,8]:
 down=np.linspace(1,.2,level+1)[1:]
 b=np.r_[down,down[::-1]]
 assert np.array_equal(b,b[::-1])
 ell=rng.normal(size=len(b)+1)
 lr=-ell[0]+ell[-1]+np.sum(b*(ell[:-1]-ell[1:]))
 reverse=-ell[-1]+ell[0]+np.sum(b*(ell[::-1][:-1]-ell[::-1][1:]))
 assert abs(lr+reverse)<1e-12,(level,lr,reverse)
print('PASS: beta-dependent Gaussian normalizer and palindromic bridge reversal (Python algebra).')

# Finite-state tempered-transition check using independent reversible kernels.
# This does NOT replace an R posterior-invariance test for the full model.
prior=np.array([.5,.5])
energy=np.array([0.0,2.4])
def target(b):
    mass=prior*np.exp(b*energy)
    return mass/mass.sum()
path=np.r_[np.linspace(1,.2,4)[1:],np.linspace(1,.2,4)[1:][::-1]]
state=0; counts=np.zeros(2,dtype=int)
for it in range(30000):
    s=[state]
    for beta in path:
        s.append(rng.choice(2,p=target(beta)))
    ll=energy[np.array(s)]
    ratio=-ll[0]+ll[-1]+np.sum(path*(ll[:-1]-ll[1:]))
    if np.log(rng.random())<ratio: state=s[-1]
    if it>=3000: counts[state]+=1
observed=counts[1]/counts.sum()
expected=target(1)[1]
assert abs(observed-expected)<0.02,(observed,expected)
print(f'PASS: finite-state bridge stationarity {observed:.4f} versus exact {expected:.4f} (Monte Carlo).')
