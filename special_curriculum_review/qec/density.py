"""Small density-matrix circuits with the untwirled pair instrument."""
import numpy as np
from code_discovery.codes import pauli
from .circuit import gate_matrix, syndrome_circuit, matrix


def superoperator(ks):
    d=ks.shape[-1]
    return np.einsum('kij,klm->iljm',ks,ks.conj()).reshape(d*d,d*d)


def local_map(rho, S, sites, N):
    sites=tuple(sites); other=tuple(i for i in range(N) if i not in sites)
    axes=sites+tuple(i+N for i in sites)+other+tuple(i+N for i in other)
    a=rho.reshape([2]*(2*N)).transpose(axes).reshape(4**len(sites),-1)
    return (S@a).reshape([2]*(2*N)).transpose(np.argsort(axes)).reshape(rho.shape)


def local_unitary(rho,u,sites,N):
    return local_map(rho,np.kron(u,u.conj()),sites,N)


def grouped_maps(instrument):
    out={}
    for flag,ks in instrument.items():
        mask=sum((x!=0)<<i for i,x in enumerate(flag))
        out[mask]=out.get(mask,0)+superoperator(ks)
    return out


def _add(branches,key,rho):
    if key in branches: branches[key]+=rho
    else: branches[key]=rho


def cycle(basis,V,instrument,decoder,initial_pairs=False,observe=True,prune=1e-15):
    """Full Kraus gates, ideal one-qubit gates, immediate sector replacement."""
    n=4; anc=n; N=n+2; d=2**n; r=len(basis)
    if V.shape!=(d,2): raise ValueError('One encoded qubit required')
    psi=np.einsum('ij,a->iaj',V/np.sqrt(2),np.array([1.,0.])).reshape(2**N)
    branches={(0,0):np.outer(psi,psi.conj())}; maps=grouped_maps(instrument); discarded=0.
    if not observe: maps={0:sum(maps.values())}
    cz=np.diag([1.,1.,1.,-1.]); czmap=np.kron(cz,cz.conj())
    gate_maps={m:S@czmap for m,S in maps.items()}
    def apply_pair(branches,sites,labels,maps):
        nonlocal discarded
        out={}
        for (flag,s),rho in branches.items():
            for mask,S in maps.items():
                new=local_map(rho,S,sites,N)
                mass=np.trace(new).real
                if mass<prune:
                    discarded+=max(0.,mass); continue
                f=flag|sum(((mask>>i)&1)<<label for i,label in enumerate(labels))
                _add(out,(f,s),new)
        return out
    if initial_pairs:
        branches=apply_pair(branches,(0,1),(0,1),maps)
        branches=apply_pair(branches,(2,3),(2,3),maps)
    reset=np.array([[1.,0.],[0.,0.]]).ravel()[:,None]@np.eye(2).ravel()[None,:]
    gates=syndrome_circuit(basis,n)
    for j,g in enumerate(gates):
        name,i,*rest=g
        if name=='CZ':
            check=next(x[2] for x in gates[j+1:] if x[0]=='M')
            branches=apply_pair(branches,(i,rest[0]),(i,n+check),gate_maps)
        elif name=='M':
            out={}
            for (flag,s),rho in branches.items():
                for outcome in (0,1):
                    P=np.diag([1.,0.] if outcome==0 else [0.,1.]); new=local_unitary(rho,P,(anc,),N)
                    mass=np.trace(new).real
                    if mass<prune:
                        discarded+=max(0.,mass); continue
                    _add(out,(flag,s|(outcome<<rest[0])),new)
            branches=out
        elif name=='RESET':
            branches={key:local_map(rho,reset,(anc,),N) for key,rho in branches.items()}
        else:
            u=gate_matrix((name,0),1); branches={key:local_unitary(rho,u,(i,),N) for key,rho in branches.items()}
    # Decode only from the record and observed flags, then trace out the ancilla.
    out=np.zeros((2*d,2*d),complex); paulis={e:np.kron(matrix(pauli(e,n)),np.eye(2)) for e in set(decoder.ravel())}
    for (flag,s),rho in branches.items():
        data=np.trace(rho.reshape(d,2,2,d,2,2),axis1=1,axis2=4).reshape(2*d,2*d)
        R=paulis[decoder[flag,s]]; out+=R@data@R.conj().T
    phi=V.reshape(2*d)/np.sqrt(2); Fe=float((phi.conj()@out@phi).real)
    logical=V.conj().T; T=np.kron(logical,np.eye(2)); logical_out=T@out@T.conj().T
    plus=np.ones(4)/2
    Fplus=float(2*(plus.conj()@logical_out@plus).real)
    return dict(entanglement_fidelity=Fe,plus_fidelity=Fplus,codespace=float(np.trace(logical_out).real),mass=float(np.trace(out).real),discarded=discarded,branches=len(branches))
