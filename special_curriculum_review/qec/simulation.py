"""Exact Pauli-frame simulation with noisy syndrome measurements."""
import numpy as np
from code_discovery.codes import bits, pauli, span, syndrome
from .circuit import propagate, syndrome_circuit, encoder, matrix


def embed_error(word, sites, n):
    out = ['I']*n
    for c,i in zip(word,sites): out[i]=c
    return bits(''.join(out))


def fault_signature(e, gates, n):
    """Return the final data error and recorded syndrome flips."""
    N = n+1; record = 0
    for g in gates:
        name,i,*rest = g
        if name=='M':
            record ^= ((e>>i)&1)<<rest[0]
        elif name=='RESET':
            e &= ~((1<<i)|(1<<(N+i)))
        else:
            e = propagate(e,g,N)
    data = (e&((1<<n)-1))|(((e>>N)&((1<<n)-1))<<n)
    return data|(record<<(2*n))


def fault_kernel(gates, n, r, cz, p1=0., pm=0., prep=0.):
    """Convolve independent gate-fault signatures; CZ errors act after CZ."""
    size = 4**n * 2**r; indices = np.arange(size)
    kernel = np.zeros(size); kernel[0]=1.
    for j,g in enumerate(gates):
        name,i,*rest = g
        if name=='CZ':
            dist = [(embed_error(w,(i,rest[0]),n+1),p) for w,p in cz.items() if p>0]
        elif name in ('H','S','SDG','X'):
            dist = [(0,1-p1)]+[(embed_error(w,(i,),n+1),p1/3) for w in 'XYZ']
        elif name=='M':
            kernel = (1-pm)*kernel+pm*kernel[indices^(1<<(2*n+rest[0]))]
            continue
        elif name=='RESET':
            dist = [(0,1-prep),(embed_error('X',(i,),n+1),prep)]
        else: raise ValueError(g)
        signatures = {}
        for e,p in dist:
            if p:
                s = fault_signature(e,gates[j+1:],n)
                signatures[s] = signatures.get(s,0.)+p
        kernel = sum(p*kernel[indices^s] for s,p in signatures.items())
    return kernel


def joint_distribution(basis, n, initial, cz, p1=0., pm=0., prep=0., order=None):
    """P(flag, recorded syndrome, final data Pauli), before recovery."""
    gates = syndrome_circuit(basis,n,order); r = len(basis)
    initial = np.atleast_2d(initial)
    indices = np.arange(4**n*2**r)
    kernel = fault_kernel(gates,n,r,cz,p1,pm,prep)
    out = np.zeros((len(initial),len(indices)))
    for e in range(4**n):
        if not initial[:,e].any(): continue
        sig = fault_signature(embed_error(pauli(e,n),range(n),n+1),gates,n)
        out += initial[:,e,None]*kernel[indices^sig]
    return out.reshape(len(initial),2**r,4**n)


def coset_table(basis,n):
    group = span(basis); seen=set(); rows=[]
    for e in range(4**n):
        if e not in seen:
            row=[e^g for g in group]; seen.update(row); rows.append(row)
    return np.asarray(rows)


def recovery_table(joint,basis,n):
    """ML over all final data cosets, using only the observed record and flag."""
    rows = coset_table(basis,n)
    scores = joint[...,rows].sum(-1)
    return rows[scores.argmax(-1),0]


def recover(joint,basis,n,decoder=None,V=None):
    if decoder is None: decoder=recovery_table(joint,basis,n)
    idx=np.arange(4**n); residual=np.zeros(4**n)
    for f in range(joint.shape[0]):
        for s in range(joint.shape[1]):
            residual += joint[f,s,idx^decoder[f,s]]
    group=np.array(span(basis)); success=residual[group].sum()
    codespace=residual[[not syndrome(e,basis,n) for e in idx]].sum()
    result=dict(success=float(success), failure=float(residual.sum()-success),
                codespace=float(codespace), outside_codespace=float(residual.sum()-codespace),
                logical_pauli_in_codespace=float(codespace-success), total=float(residual.sum()))
    if V is not None:
        state=V@np.ones(V.shape[1])/np.sqrt(V.shape[1])
        fidelity=np.array([abs(state.conj()@matrix(pauli(e,n))@state)**2 for e in idx])
        result['plus_fidelity']=float(residual@fidelity)
    return result, residual


def ideal_distribution(basis,n,initial):
    initial=np.atleast_2d(initial)
    joint=np.zeros((len(initial),2**len(basis),4**n))
    for e in range(4**n): joint[:,syndrome(e,basis,n),e]=initial[:,e]
    return joint


def exact_instrument_cycle(basis, V, instrument, decoder):
    """Two disjoint pair channels, ideal recovery, no Pauli twirl."""
    n=4; d=2**n; plus=V@np.ones(V.shape[1])/np.sqrt(V.shape[1]); k=V.shape[1]
    rho=plus[:,None]@plus.conj()[None,:]
    paulis={e:matrix(pauli(e,n)) for e in set(decoder.ravel())}
    identity=np.eye(d); projectors=[]
    for s in range(2**len(basis)):
        P=identity.copy().astype(complex)
        for i,g in enumerate(basis): P=P@(identity+(-1)**(s>>i&1)*matrix(pauli(g,n)))/2
        projectors.append(P)
    # Pair superoperators use row-major vectorization.
    maps={}
    for f,ks in instrument.items():
        mask=sum((x!=0)<<i for i,x in enumerate(f))
        sm=np.einsum('kij,klm->iljm',ks,ks.conj()).reshape(16,16)
        maps[mask]=maps.get(mask,0)+sm
    Fplus=Fe=survival=0.; masses={}
    # Apply each pair map to the output of the encoded reference state.
    # A reference register gives entanglement fidelity in one calculation.
    psi=V.reshape(d*k)/np.sqrt(k)
    ref=psi[:,None]@psi.conj()[None,:]
    def apply_pair(state, A, B, refdim):
        x=state.reshape(4,4,refdim,4,4,refdim)
        x=np.einsum('acik,ibjkdq->abjcdq', A.reshape(4,4,4,4),x,optimize=True)
        x=np.einsum('bdik,aijckq->abjcdq', B.reshape(4,4,4,4),x,optimize=True)
        return x.reshape(d*refdim,d*refdim)
    for a,A in maps.items():
        for b,B in maps.items():
            flag=a|(b<<2)
            noisy=apply_pair(rho,A,B,1); ent=apply_pair(ref,A,B,k)
            masses[flag]=float(np.trace(noisy).real)
            for s,P in enumerate(projectors):
                R=paulis[decoder[flag,s]]@P; T=np.kron(R,np.eye(k))
                out=R@noisy@R.conj().T
                Fplus+=float((plus.conj()@out@plus).real)
                survival+=float(np.trace(V.conj().T@out@V).real)
                v=T.conj().T@psi
                Fe+=float((v.conj()@ent@v).real)
    return dict(plus_fidelity=Fplus, entanglement_fidelity=Fe, codespace=survival, total=float(sum(masses.values())))


def _walsh(x):
    x=x.copy(); step=1
    while step<x.shape[1]:
        a=x.reshape(len(x),-1,2*step)
        left=a[:,:,:step].copy(); right=a[:,:,step:].copy()
        a[:,:,:step]=left+right; a[:,:,step:]=left-right
        step*=2
    return x


def _zeta(x,inverse=False):
    x=x.copy(); step=1
    while step<len(x):
        a=x.reshape(-1,2*step,x.shape[1])
        if inverse: a[:,step:]-=a[:,:step]
        else: a[:,step:]+=a[:,:step]
        step*=2
    return x


def flag_transform(x):
    return _walsh(_zeta(x))


def flag_inverse(x):
    return _zeta(_walsh(x)/x.shape[1],inverse=True)


def flagged_joint(basis,n,initial,cz_flags,p1=0.,pm=0.,prep=0.,order=None):
    """Immediate replacement after each flagged gate; OR-combine location flags."""
    r=len(basis); gates=syndrome_circuit(basis,n,order)
    shape=(2**(n+r),4**n*2**r); initial=np.atleast_2d(initial)
    if initial.shape[0]>2**n: raise ValueError('Expected initial data flags')
    start=np.zeros(shape)
    for e in range(4**n):
        if initial[:,e].any():
            sig=fault_signature(embed_error(pauli(e,n),range(n),n+1),gates,n)
            start[:len(initial),sig]+=initial[:,e]
    transformed=flag_transform(start)
    for j,g in enumerate(gates):
        name,i,*rest=g
        event=np.zeros(shape)
        if name=='CZ':
            check=next(x[2] for x in gates[j+1:] if x[0]=='M')
            sites=(i,rest[0]); labels=[s if s<n else n+check for s in sites]
            for flag,q in cz_flags.items():
                mask=sum((int(v)!=0)<<label for v,label in zip(flag,labels))
                for w,p in q.items():
                    if p:
                        sig=fault_signature(embed_error(w,sites,n+1),gates[j+1:],n)
                        event[mask,sig]+=p
        elif name=='M':
            event[0,0]=1-pm; event[0,1<<(2*n+rest[0])]=pm
        else:
            dist=[(0,1-prep),(embed_error('X',(i,),n+1),prep)] if name=='RESET' else [(0,1-p1)]+[(embed_error(w,(i,),n+1),p1/3) for w in 'XYZ']
            for e,p in dist:
                if p: event[0,fault_signature(e,gates[j+1:],n)]+=p
        if event[0,0]==1 and np.count_nonzero(event)==1: continue
        transformed *= flag_transform(event)
    out=flag_inverse(transformed)
    if out.min() < -1e-10: raise ArithmeticError('Negative probability')
    out=np.maximum(out,0)
    out*=initial.sum()/out.sum()
    return out.reshape(shape[0],2**r,4**n)


def echo_pair(cz):
    """Two noisy CZs whose ideal composition is identity."""
    out={pauli(e,2):0. for e in range(16)}
    for a,p in cz.items():
        e=propagate(bits(a),('CZ',0,1),2)
        for b,q in cz.items(): out[pauli(e^bits(b),2)]+=p*q
    return out


def encoding_faults(gates,n,cz,p1=0.):
    """Pauli distribution after a routed encoder with a spare ancilla."""
    indices=np.arange(4**n); probabilities=np.zeros(len(indices)); probabilities[0]=1
    for j,g in enumerate(gates):
        name,i,*rest=g
        dist=[(embed_error(w,(i,rest[0]),n+1),p) for w,p in cz.items()] if name=='CZ' else [(0,1-p1)]+[(embed_error(w,(i,),n+1),p1/3) for w in 'XYZ']
        signatures={}
        for e,p in dist:
            if p:
                s=fault_signature(e,gates[j+1:],n)
                signatures[s]=signatures.get(s,0.)+p
        probabilities=sum(p*probabilities[indices^s] for s,p in signatures.items())
    return probabilities


def xor_convolve(a,b):
    indices=np.arange(len(a)); return sum(p*b[indices^e] for e,p in enumerate(a) if p)
