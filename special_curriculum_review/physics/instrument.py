"""Output-sector instrument and flagged qubit replacement."""
from itertools import product
import numpy as np
from .model import COMP, pauli_basis


def sector_instrument(kraus):
    sectors = ((0, 1), (2,), (3,))
    out = {}
    for flag in product(range(3), repeat=2):
        rows = [4*a+b for a, b in product(*(sectors[f] for f in flag))]
        out[flag] = kraus[:, rows, :]
    return out


def replacement_instrument(kraus, target):
    """Measure both sector labels, replace noncomputational sites by I/2."""
    out = {}
    for flag, block in sector_instrument(kraus).items():
        lost = [i for i, f in enumerate(flag) if f]
        mats = []
        for replacement in product(range(2), repeat=len(lost)):
            embedding = np.zeros((4, block.shape[1]))
            for j, surviving in enumerate(product(*(range(2) if not f else (0,) for f in flag))):
                index = list(surviving)
                for i, value in zip(lost, replacement):
                    index[i] = value
                embedding[2*index[0]+index[1], j] = 2**(-len(lost)/2)
            mats.extend(embedding @ block)
        # Error after the target operation, with the output flag retained.
        cz = np.diag([1, 1, 1, -1])
        out[flag] = cz @ target.conj().T @ np.asarray(mats) @ cz
    return out


def twirl_instrument(instrument):
    basis = list(pauli_basis(2))
    return {flag: {word: float(np.sum(abs(np.trace(P.conj().T @ ks, axis1=1, axis2=2))**2)/16)
                   for word, P in basis} for flag, ks in instrument.items()}


def outcome_effects(instrument):
    return {flag: np.einsum('kij,kil->jl', ks.conj(), ks) for flag, ks in instrument.items()}
