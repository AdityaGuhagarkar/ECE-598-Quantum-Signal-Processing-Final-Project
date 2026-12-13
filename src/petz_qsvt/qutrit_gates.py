"""Qutrit-compatible gates.

Basis:
    |0>: computational zero
    |1>: computational one
    |2>: erasure flag |e>

These gates reproduce their qubit counterparts on the computational
subspace and leave basis states containing erasure flags unchanged.
"""

import cirq
import numpy as np


__all__ = ["H3", "CNOT3"]


# -------------------------------------------------------------------
# Hadamard
# -------------------------------------------------------------------

_H3_MATRIX = np.array(
    [
        [1 / np.sqrt(2),  1 / np.sqrt(2), 0],
        [1 / np.sqrt(2), -1 / np.sqrt(2), 0],
        [0,               0,             1],
    ],
    dtype=np.complex128,
)

H3 = cirq.MatrixGate(
    _H3_MATRIX,
    qid_shape=(3,),
    name="H3",
)


# -------------------------------------------------------------------
# Controlled NOT
# -------------------------------------------------------------------

# Two-qutrit basis ordering:
# |00>, |01>, |0e>, |10>, |11>, |1e>, |e0>, |e1>, |ee>
#
# Swap |10> and |11>; leave all other basis states unchanged.

_CNOT3_MATRIX = np.eye(9, dtype=np.complex128)

_CNOT3_MATRIX[3, 3] = 0
_CNOT3_MATRIX[4, 4] = 0
_CNOT3_MATRIX[3, 4] = 1
_CNOT3_MATRIX[4, 3] = 1

CNOT3 = cirq.MatrixGate(
    _CNOT3_MATRIX,
    qid_shape=(3, 3),
    name="CNOT3",
)
