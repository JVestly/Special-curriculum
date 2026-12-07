"""Phase-free Pauli arithmetic and exact finite code searches."""
from itertools import combinations, product
import numpy as np

def bits(word):
    n=len(word)
    return sum((c in 'XY')<<i for i,c in enumerate(word)) | sum((c in 'YZ')<<(n+i) for i,c in enumerate(word))

def pauli(e,n):
    return ''.join('IXZY'[((e>>i)&1)+2*((e>>(n+i))&1)] for i in range(n))

def symp(a,b,n):
    m=(1<<n)-1
    return (((a&m)&(b>>n))^((a>>n)&(b&m))).bit_count()%2

def weight(e,n):
    return ((e&((1<<n)-1))|(e>>n)).bit_count()

def span(basis):
    group={0}
    for g in basis: group|={e^g for e in group}
    return tuple(sorted(group))

def syndrome(e,basis,n):
    return sum(symp(e,g,n)<<i for i,g in enumerate(basis))

def distance(basis,n):
    group=set(span(basis))
    return min(weight(e,n) for e in range(1,4**n) if e not in group and not syndrome(e,basis,n))

def correctable(basis,errors,n):
    group=set(span(basis))
    return all(a^b in group or syndrome(a^b,basis,n) for a,b in combinations(errors,2))

def enumerate_codes(n,k):
    """Enumerate distinct isotropic subspaces, not generator presentations."""
    r=n-k; groups={ (0,): () }
    for _ in range(r):
        nxt={}
        for group,basis in groups.items():
            for e in range(1,4**n):
                if e in group or any(symp(e,g,n) for g in basis): continue
                new=tuple(sorted((*group,*(e^g for g in group))))
                if new not in nxt: nxt[new]=basis+(e,)
        groups=nxt
    return list(groups.values())

def cosets(basis,n):
    group=span(basis); seen=set(); rows=[]; syn=[]
    for e in range(4**n):
        if e in seen: continue
        row=[e^g for g in group]; seen.update(row)
        rows.append(row); syn.append(syndrome(e,basis,n))
    order=np.argsort(syn,kind='stable')
    return np.array(rows)[order].reshape(2**len(basis),4**(n-len(basis)),len(group))

def ml_success(basis,probabilities,n):
    return probabilities[cosets(basis,n)].sum(-1).max(-1).sum()

def independent_noise(n,p,eta=1.):
    q=dict(I=1-p,X=p/(eta+2),Y=p/(eta+2),Z=p*eta/(eta+2))
    out=np.zeros(4**n)
    for w in product('IXYZ',repeat=n): out[bits(w)]=np.prod([q[c] for c in w])
    return out

def pair_noise(q):
    out=np.zeros(256)
    for a,b in product(q,repeat=2): out[bits(a+b)]=q[a]*q[b]
    return out

def uniform_pair(q):
    return {s:q['II'] if s=='II' else (sum(q.values())-q['II'])/15 for s in q}

def candidate_table(n=4,k=1,d=2):
    candidates=[b for b in enumerate_codes(n,k) if distance(b,n)>=d]
    return candidates,np.stack([cosets(b,n) for b in candidates])

def failures(table,probabilities):
    return 1-probabilities[table].sum(-1).max(-1).sum(-1)/probabilities.sum()

def describe(basis,n):
    return ', '.join(pauli(g,n) for g in basis)
