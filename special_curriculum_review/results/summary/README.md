# Results

Four data qubits, one logical qubit, distance at least two. Ideal encoding unless otherwise specified. The figures use the saved simulation outputs; no fit or extrapolation.

| Figure | Data |
|---|---|
| [Pauli weights](01_pauli.svg) | [CSV](pauli.csv) |
| [Finite blockade](02_blockade.svg) | [CSV](physical.csv) |
| [Code comparison](03_flagged_codes.svg) | [CSV](codes.csv) |
| [Net QEC benefit, conditional Pauli echo](04_qec_benefit.svg) | [CSV](echo.csv) |
| [Failure components](05_failure_components.svg) | [CSV](codes.csv) |
| [Flag visibility](06_heralding.svg) | [CSV](visibility.csv) |

[MaxSAT checks](maxsat.csv) · [Kraus comparison](kraus.csv)

H: seed ZZII. ε: no Hamiltonian seed. Strict: all single Z errors correctable. Flag: immediate replacement with an observed sector flag. Out-of-model decay is not verified trap loss. The echo benchmark and flagged-pair benchmark are distinct. Failure includes residual errors outside the codespace. Two MaxSAT runs timed out (unknown); the enumerated objectives are not solver certificates.
