"""Reduced neutral-atom model; frequencies are angular rad/us internally."""
from dataclasses import dataclass
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import polar
from numpy.polynomial.hermite import hermgauss

PAULI = dict(I=np.eye(2), X=np.array([[0,1],[1,0]]), Y=np.array([[0,-1j],[1j,0]]), Z=np.diag([1,-1]))
COMP = np.array([0,1,4,5])

@dataclass(frozen=True)
class Parameters:
    omega: float = 4.6
    blockade: float = 450.
    lifetime_r: float = 88.
    lifetime_e: float = .110
    omega_blue: float = 237.
    omega_red: float = 303.
    delta_e: float = 7800.
    branches_r: tuple = (.053,.053,.894)
    branches_e: tuple = (.1354,.2504,.6142)
    t2star: float = 3.
    @property
    def duration(self):
        return 1.215/self.omega
    def phase(self,t):
        return 2*np.pi*.1122*np.cos(1.0431*2*np.pi*self.omega*t+.7318)

def transition(d,i,j):
    a=np.zeros((d,d),complex); a[i,j]=1
    return a

def site(a,i):
    eye=np.eye(len(a))
    return np.kron(a,eye) if i==0 else np.kron(eye,a)

def hamiltonian(t=0., p=Parameters(), hf=0., rydberg=True, d=3, detuning=0., asymmetry=0.):
    """Two atoms, with an optional hyperfine drive and site asymmetry."""
    nr=transition(d,2,2)
    hr=transition(d,1,2)*np.exp(1j*p.phase(t))*np.pi*p.omega*rydberg
    hh=transition(d,0,1)*np.pi*hf
    h=hr+hr.conj().T+hh+hh.conj().T-detuning*nr
    return site(h,0)+site(h+asymmetry*nr,1)+2*np.pi*p.blockade*np.kron(nr,nr)

def embed_qutrit(h):
    n=round(np.log(len(h))/np.log(3)); idx=[int(''.join(['00','01','11'][x] for x in a),2) for a in product(range(3),repeat=n)]
    out=np.zeros((4**n,4**n),complex); out[np.ix_(idx,idx)]=h
    return out,idx

def pauli_basis(n):
    for word in product('IXYZ',repeat=n):
        a=np.ones((1,1),complex)
        for x in word: a=np.kron(a,PAULI[x])
        yield ''.join(word),a

def pauli_symmetries(h, tol=1e-9):
    n=round(np.log2(len(h)))
    return [word for word,a in pauli_basis(n) if np.linalg.norm(a@h-h@a)<tol]

def swap(d):
    return np.eye(d*d).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)

def jump_operators(t,p,scattering=True,decay=True):
    local=[]
    for dst,br in zip((0,1,3),p.branches_r):
        if decay: local.append(np.sqrt(br/p.lifetime_r)*transition(4,dst,2))
    if scattering:
        for dst,br in zip((0,1,3),p.branches_e):
            a=(p.omega_blue*np.exp(-1j*p.phase(t))*transition(4,dst,1)+p.omega_red*transition(4,dst,2))/(2*p.delta_e)
            local.append(np.sqrt(br/p.lifetime_e)*a)
    return [site(a,i) for a in local for i in range(2)]

def integrate(initial,p=Parameters(), detuning=0., scattering=True,decay=True,times=None,rtol=1e-10):
    initial=np.asarray(initial,complex)
    shape=initial.shape
    from scipy.sparse import csr_matrix, kron, eye
    from types import SimpleNamespace
    # The phase dependence is linear in sin(phi) and cos(phi).
    ident=eye(16,format='csr',dtype=complex)
    def liouvillian(phi):
        fixed=SimpleNamespace(**vars(p),phase=lambda t:phi)
        h=csr_matrix(hamiltonian(0,fixed,d=4,detuning=detuning))
        L=-1j*(kron(h,ident,format='csr')-kron(ident,h.T,format='csr'))
        for c in jump_operators(0,fixed,scattering,decay):
            c=csr_matrix(c); a=c.conj().T@c
            L+=kron(c,c.conj(),format='csr')-(kron(a,ident,format='csr')+kron(ident,a.T,format='csr'))/2
        return L
    plus,minus,quarter=(liouvillian(phi) for phi in (0,np.pi,np.pi/2))
    constant=(plus+minus)/2
    cosine=(plus-minus)/2
    sine=quarter-constant
    def rhs(t,y):
        rho=y.reshape(-1,256).T
        phi=p.phase(t)
        out=constant@rho+np.cos(phi)*(cosine@rho)+np.sin(phi)*(sine@rho)
        return out.T.ravel()
    sol=solve_ivp(rhs,(0,p.duration),initial.ravel(),method='DOP853',t_eval=times,rtol=rtol,atol=rtol/100)
    if not sol.success: raise RuntimeError(sol.message)
    return sol.t,sol.y.T.reshape(-1,*shape)

def reference(p=Parameters()):
    def rhs(t,y): return (-1j*hamiltonian(t,p,d=4)@y.reshape(16,16)).ravel()
    sol=solve_ivp(rhs,(0,p.duration),np.eye(16,dtype=complex).ravel(),method='DOP853',rtol=2e-9,atol=2e-11)
    if not sol.success: raise RuntimeError(sol.message)
    block=sol.y[:,-1].reshape(16,16)[np.ix_(COMP,COMP)]
    return polar(block)[0],block

def channel(p=Parameters(),order=7,scattering=True,decay=True,detuning=True,rtol=1e-10):
    initial=np.zeros((16,16,16),complex)
    for a,b in product(range(4),repeat=2): initial[4*a+b,COMP[a],COMP[b]]=1
    nodes,weights=hermgauss(order) if detuning else (np.array([0.]),np.array([np.sqrt(np.pi)]))
    out=np.zeros_like(initial)
    for x,w in zip(nodes,weights/np.sqrt(np.pi)):
        _,states=integrate(initial,p,2*x/p.t2star,scattering,decay,times=[p.duration],rtol=rtol)
        out+=w*states[-1]
    choi=out.reshape(4,4,16,16).transpose(0,2,1,3).reshape(64,64)
    values,vectors=np.linalg.eigh((choi+choi.conj().T)/2)
    if values.min() < -max(1e-10, 10*rtol): raise ValueError('Choi matrix is not positive')
    kraus=np.array([np.sqrt(v)*vectors[:,i].reshape(4,16).T for i,v in enumerate(values) if v>1e-12])
    return kraus,values

def sector_probabilities(rho):
    diag=np.diagonal(rho,axis1=-2,axis2=-1).real
    loss=np.array([3 in divmod(i,4) for i in range(16)])
    r=np.array([2 in divmod(i,4) for i in range(16)]) & ~loss
    return np.stack([diag[...,COMP].sum(-1),diag[...,r].sum(-1),diag[...,loss].sum(-1)],axis=-1)

def analyze(kraus, target):
    blocks=kraus[:,COMP,:]
    errors=target.conj().T@blocks
    q={s:float(np.sum(abs(np.trace(a.conj().T@errors,axis1=1,axis2=2))**2)/16) for s,a in pauli_basis(2)}
    rho=np.sum(kraus@kraus.conj().transpose(0,2,1),axis=0)/4
    surv,r,l=sector_probabilities(rho)
    # Haar averaged fidelity including leakage, against a specified unitary.
    avg=(surv+4*q['II'])/5
    return dict(pauli=q,survival=float(surv),residual_r=float(r),loss=float(l),average_fidelity=float(avg),trace_error=float(np.max(abs(np.sum(kraus.conj().transpose(0,2,1)@kraus,axis=0)-np.eye(4)))))

def local_phase_corrected_cz(uref):
    """CZ with input-independent single-qubit phase corrections inferred from reference."""
    phase=np.angle(np.diag(uref)); return np.diag(np.exp(1j*np.array([phase[0],phase[1],phase[2],phase[1]+phase[2]-phase[0]+np.pi])))
