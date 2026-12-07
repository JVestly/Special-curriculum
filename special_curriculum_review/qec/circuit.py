"""Clifford encoding and sequential ancilla measurements."""
from itertools import product
import numpy as np
from code_discovery.codes import bits, pauli, span, symp, syndrome
from physics.model import PAULI

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
S = np.diag([1, 1j])
ONE = {'H': H, 'S': S, 'SDG': S.conj().T, 'X': PAULI['X']}


def matrix(word):
    out = np.ones((1, 1), complex)
    for c in word:
        out = np.kron(out, PAULI[c])
    return out


def gate_matrix(gate, n):
    name, i, *rest = gate
    if name == 'CZ':
        j = rest[0]
        z = np.arange(2**n)
        return np.diag(1-2*((z>>(n-1-i)&1)*(z>>(n-1-j)&1)))
    out = np.ones((1, 1), complex)
    for j in range(n):
        out = np.kron(out, ONE[name] if i==j else PAULI['I'])
    return out


def propagate(e, gate, n):
    name, i, *rest = gate
    x, z = (e>>i)&1, (e>>(n+i))&1
    if name=='H':
        if x!=z: e ^= (1<<i)|(1<<(n+i))
    elif name in ('S','SDG'):
        e ^= x<<(n+i)
    elif name=='CZ':
        j = rest[0]
        e ^= (x<<(n+j)) ^ (((e>>j)&1)<<(n+i))
    elif name!='X':
        raise ValueError(gate)
    return e


def cnot(i, j):
    return [('H',j), ('CZ',i,j), ('H',j)]


def swap(i, j):
    return cnot(i,j)+cnot(j,i)+cnot(i,j)


def invert(gate):
    return ({'S':'SDG','SDG':'S'}.get(gate[0],gate[0]), *gate[1:])


def encoder(basis, n):
    """Reduce signed generators to Z checks, then invert the circuit."""
    rows = list(basis); mats = [matrix(pauli(e,n)) for e in rows]
    if len(span(rows))!=2**len(rows) or any(symp(a,b,n) for a in rows for b in rows):
        raise ValueError('Invalid stabilizers')
    gates = []; unitary = np.eye(2**n, dtype=complex)
    def apply(g):
        nonlocal unitary, rows, mats
        u = gate_matrix(g,n); gates.append(g); unitary = u@unitary
        rows = [propagate(e,g,n) for e in rows]
        mats = [u@m@u.conj().T for m in mats]
    for i in range(len(rows)):
        for j in range(i):
            if rows[i]>>(n+j)&1:
                rows[i] ^= rows[j]; mats[i] = mats[i]@mats[j]
        pivot = next(j for j in range(i,n) if ((rows[i]>>j)|(rows[i]>>(n+j)))&1)
        if pivot!=i:
            for g in swap(i,pivot): apply(g)
        for j in range(i,n):
            c = pauli(rows[i],n)[j]
            if c=='Y': apply(('SDG',j))
            if c in 'XY': apply(('H',j))
        for j in range(i+1,n):
            if rows[i]>>(n+j)&1:
                for g in cnot(j,i): apply(g)
        if rows[i] != 1<<(n+i): raise AssertionError('Elimination failed')
        if np.trace(mats[i]@matrix(pauli(rows[i],n))).real<0:
            apply(('X',i))
    enc = [invert(g) for g in gates[::-1]]
    V = unitary.conj().T[:, :2**(n-len(rows))]
    return enc, V


def syndrome_circuit(basis, n, order=None):
    """One resettable ancilla; all gates are sequential."""
    gates = []
    for i in range(len(basis)) if order is None else order:
        word = pauli(basis[i],n); rotations = []
        for j,c in enumerate(word):
            if c=='Y': rotations.append(('SDG',j))
            if c in 'XY': rotations.append(('H',j))
        gates.append(('RESET',n)); gates += rotations+[('H',n)]
        gates += [('CZ',j,n) for j,c in enumerate(word) if c!='I']
        gates += [('H',n)]+[invert(g) for g in rotations[::-1]]
        gates.append(('M',n,i))
    return gates


def required_edges(gates):
    return {tuple(sorted(g[1:])) for g in gates if g[0]=='CZ'}


def check_layout(gates, edges):
    return required_edges(gates).issubset({tuple(sorted(e)) for e in edges})


def layout(n, radius=2., spacing=1.5):
    """Illustrative fixed star layout, not a measured gate range."""
    theta = 2*np.pi*np.arange(n)/n
    pos = np.vstack([spacing*np.column_stack([np.cos(theta),np.sin(theta)]), [0.,0.]])
    edges = [(i,j) for i in range(n+1) for j in range(i+1,n+1) if np.linalg.norm(pos[i]-pos[j])<=radius]
    return pos, edges


def route_star(gates,n):
    """Route data-data CZs through a spare central atom, restoring the mapping."""
    out=[]
    for g in gates:
        if g[0]!='CZ' or n in g[1:]: out.append(g)
        else:
            i,j=g[1:]; out+=swap(i,n)+[('CZ',n,j)]+swap(i,n)
    return out
