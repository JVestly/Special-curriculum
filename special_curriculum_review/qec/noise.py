"""Pauli distributions with classical erasure flags."""
from itertools import product
import numpy as np
from code_discovery.codes import bits, pauli, cosets


def pair_distribution(q):
    return np.array([q.get(pauli(e,2),0.) for e in range(16)])


def pair_product(q):
    out = np.zeros(256)
    for a,b in product(range(16),repeat=2):
        out[bits(pauli(a,2)+pauli(b,2))] = q[a]*q[b]
    return out


def flagged_pairs(twirled):
    """Flags retain the location, not the type, of noncomputational output."""
    pair = np.zeros((4,16))
    for flag, q in twirled.items():
        mask = sum((int(f)!=0)<<i for i,f in enumerate(flag))
        pair[mask] += pair_distribution(q)
    out = np.zeros((16,256))
    for a,b in product(range(4),repeat=2):
        for x,y in product(range(16),repeat=2):
            out[a|(b<<2),bits(pauli(x,2)+pauli(y,2))] = pair[a,x]*pair[b,y]
    return out


def independent_erasure(probabilities, n, q):
    """Independent known-location erasure, followed by maximally mixed replacement."""
    q = np.broadcast_to(q,(n,)); out = np.zeros((2**n,4**n)); indices = np.arange(4**n)
    for mask in range(2**n):
        erased = [i for i in range(n) if mask>>i&1]
        mass = np.prod([q[i] if mask>>i&1 else 1-q[i] for i in range(n)])
        row = probabilities.copy()
        for i in erased:
            x,z = 1<<i,1<<(n+i)
            row = (row+row[indices^x]+row[indices^z]+row[indices^x^z])/4
        out[mask] = mass*row
    return out


def flagged_success(table, probabilities):
    return sum(row[table].sum(-1).max(-1).sum(-1) for row in probabilities)


def erasure_correctable(basis, n, mask):
    from code_discovery.codes import span, syndrome
    group = set(span(basis)); allowed = mask|(mask<<n)
    return all(e in group or syndrome(e,basis,n) for e in range(4**n) if not e&~allowed)


def observed_flags(twirled, efficiency_r=1., efficiency_L=1.):
    """Hide a fraction of replacement flags without changing the quantum map."""
    efficiency={'0':0.,'1':efficiency_r,'2':efficiency_L}; out={}
    for flag,q in twirled.items():
        for observed in product(*[('0',f) if f!='0' else ('0',) for f in flag]):
            mass=np.prod([efficiency[f] if o!='0' else 1-efficiency[f] for f,o in zip(flag,observed)])
            key=''.join(observed); row=out.setdefault(key,{w:0. for w in q})
            for w,p in q.items(): row[w]+=mass*p
    return out
