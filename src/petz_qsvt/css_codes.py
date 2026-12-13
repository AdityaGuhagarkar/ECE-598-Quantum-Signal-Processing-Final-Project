"""CSS encoding, inverse decoding, and qutrit erasure noise.

Physical qubits are represented as qutrits:

    |0>: computational zero
    |1>: computational one
    |2>: erasure flag |e>

Qutrit ordering:
    q[0:k]: logical input qubits
    q[k:n]: ancillas initialized to |0>

Currently supported CSS code:
    [[4, 2, 2]], stabilized by XXXX and ZZZZ.

The parameters n, k, and d alone do not uniquely specify a CSS code.
Additional codes require their own stabilizer construction and encoder.

Dependencies:
    cirq
    numpy
    qutrit_gates.py, exporting H3 and CNOT3
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral, Real

import cirq
import numpy as np

from .qutrit_gates import H3, CNOT3


__all__ = [
    "CSSCode",
    "ErasureChannel",
    "erasure_noise_channel",
    "embed_qubit_state",
]


# -------------------------------------------------------------------
# Validation helpers
# -------------------------------------------------------------------

def _validate_integer(name: str, value: int) -> int:
    """Validate and convert a Python or NumPy integer."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer.")

    return int(value)


def _validate_probability(value: float) -> float:
    """Validate an erasure probability."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise TypeError("Erasure probability must be a real number.")

    probability = float(value)

    if not np.isfinite(probability):
        raise ValueError("Erasure probability must be finite.")

    if not 0.0 <= probability <= 1.0:
        raise ValueError("Erasure probability must be in [0, 1].")

    return probability


def _validate_qutrits(
    qutrits: Sequence[cirq.Qid],
    *,
    expected_count: int | None = None,
) -> tuple[cirq.Qid, ...]:
    """Validate a nonempty collection of distinct dimension-3 Qids."""
    try:
        targets = tuple(qutrits)
    except TypeError as exc:
        raise TypeError("qutrits must be an iterable of Cirq Qids.") from exc

    if expected_count is not None and len(targets) != expected_count:
        raise ValueError(
            f"Expected {expected_count} qutrits; received {len(targets)}."
        )

    if not targets:
        raise ValueError("At least one qutrit is required.")

    if any(not isinstance(q, cirq.Qid) for q in targets):
        raise TypeError("Every target must be a Cirq Qid.")

    if len(set(targets)) != len(targets):
        raise ValueError("Targets must be distinct.")

    if any(q.dimension != 3 for q in targets):
        raise ValueError(
            "Every target must have dimension 3: |0>, |1>, and |e>."
        )

    return targets


# -------------------------------------------------------------------
# CSS code
# -------------------------------------------------------------------

@dataclass(frozen=True)
class CSSCode:
    """A supported [[n, k, d]] CSS code.

    Args:
        n: Number of physical qubits.
        k: Number of logical qubits.
        d: Code distance.

    Qutrit ordering:
        q[0:k]: logical input qubits
        q[k:n]: ancillas

    Encoding requires ancillas initialized to |0> and no initial
    erasure flags in the encoded block. A circuit alone cannot verify
    these state-preparation requirements.

    For [[4, 2, 2]]:
        q[0], q[1]: logical inputs
        q[2], q[3]: ancillas
        stabilizers: XXXX, ZZZZ

    The decoder is the inverse encoder, not a recovery operation.
    """

    n: int
    k: int
    d: int

    def __post_init__(self) -> None:
        for name in ("n", "k", "d"):
            value = _validate_integer(name, getattr(self, name))
            object.__setattr__(self, name, value)

        if self.n <= 0:
            raise ValueError("n must be positive.")

        if not 1 <= self.k <= self.n:
            raise ValueError("k must satisfy 1 <= k <= n.")

        if not 1 <= self.d <= self.n:
            raise ValueError("d must satisfy 1 <= d <= n.")

        if (self.n, self.k, self.d) != (4, 2, 2):
            raise NotImplementedError(
                f"An encoder for [[{self.n}, {self.k}, {self.d}]] "
                "has not been implemented. The parameters n, k, d "
                "alone do not uniquely specify a CSS code."
            )

    @property
    def stabilizers(self) -> tuple[str, ...]:
        """Return the stabilizer generators in physical-qubit order."""
        return ("XXXX", "ZZZZ")

    @property
    def number_of_ancillas(self) -> int:
        """Return the number of encoding ancillas."""
        return self.n - self.k

    def encoding_circuit(
        self,
        qutrits: Sequence[cirq.Qid],
    ) -> cirq.Circuit:
        """Build an encoder without modifying another circuit.

        For [[4, 2, 2]], computational-basis inputs transform as:

            |a b 0 0> ->
                (
                    |a b 0 (a XOR b)>
                    + |(1-a) (1-b) 1 (1-(a XOR b))>
                ) / sqrt(2)

        By linearity, this encodes arbitrary logical superpositions,
        including inputs entangled with an external reference.
        """
        q = _validate_qutrits(
            qutrits,
            expected_count=self.n,
        )

        operations = [
            # Store the logical-input parity in the last ancilla.
            CNOT3.on(q[0], q[3]),
            CNOT3.on(q[1], q[3]),

            # Create the complementary basis-state component.
            H3.on(q[2]),
            CNOT3.on(q[2], q[0]),
            CNOT3.on(q[2], q[1]),
            CNOT3.on(q[2], q[3]),
        ]

        # One operation per moment preserves the specified ordering.
        return cirq.Circuit(
            cirq.Moment([operation])
            for operation in operations
        )

    def decoding_circuit(
        self,
        qutrits: Sequence[cirq.Qid],
    ) -> cirq.Circuit:
        """Return the inverse encoder while preserving gate display names.

        The current encoder uses only H3 and CNOT3, which are self-inverse.
        Its inverse therefore consists of the same gates in reverse order.
        """
        encoder = self.encoding_circuit(qutrits)

        return cirq.Circuit(
            cirq.Moment(moment.operations)
            for moment in reversed(tuple(encoder))
        )

    def encoder(
        self,
        circuit: cirq.Circuit,
        qutrits: Sequence[cirq.Qid],
    ) -> None:
        """Append the CSS encoder after all existing circuit moments."""
        self._validate_circuit(circuit)

        # Build and validate before modifying the destination circuit.
        encoder = self.encoding_circuit(qutrits)
        self._append_circuit(circuit, encoder)

    def decoder(
        self,
        circuit: cirq.Circuit,
        qutrits: Sequence[cirq.Qid],
    ) -> None:
        """Append the inverse CSS encoder after existing circuit moments.

        Without intervening noise, decoding restores the logical input
        and the |0> ancillas.

        With intervening erasure noise, decoding alone does not recover
        lost information.
        """
        self._validate_circuit(circuit)

        decoder = self.decoding_circuit(qutrits)
        self._append_circuit(circuit, decoder)

    def encode(
        self,
        circuit: cirq.Circuit,
        qutrits: Sequence[cirq.Qid],
    ) -> None:
        """Alias for encoder()."""
        self.encoder(circuit, qutrits)

    def decode(
        self,
        circuit: cirq.Circuit,
        qutrits: Sequence[cirq.Qid],
    ) -> None:
        """Alias for decoder()."""
        self.decoder(circuit, qutrits)

    @staticmethod
    def _validate_circuit(circuit: cirq.Circuit) -> None:
        if not isinstance(circuit, cirq.Circuit):
            raise TypeError("circuit must be a cirq.Circuit.")

    @staticmethod
    def _append_circuit(
        destination: cirq.Circuit,
        source: cirq.Circuit,
    ) -> None:
        """Append complete moments after the existing circuit."""
        for moment in source:
            destination.append(moment)


# -------------------------------------------------------------------
# Erasure noise channel
# -------------------------------------------------------------------

@dataclass(frozen=True)
class ErasureChannel(cirq.Gate):
    """Single-qutrit erasure channel with probability p.

    The channel is:

        E_p(rho) = (1-p) rho + p |e><e| Tr(rho)

    Kraus operators:

        K_identity = sqrt(1-p) I
        K_0 = sqrt(p) |e><0|
        K_1 = sqrt(p) |e><1|
        K_e = sqrt(p) |e><e|

    This is a trace-preserving channel on the full qutrit space.
    An already-erased qutrit remains erased.

    When applied to one subsystem of an entangled state, the erased
    branch discards that subsystem and replaces it with |e>.

    Use a DensityMatrixSimulator for ensemble-state simulation.
    """

    probability: float

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "probability",
            _validate_probability(self.probability),
        )

    def _qid_shape_(self) -> tuple[int, ...]:
        return (3,)

    def _kraus_(self) -> tuple[np.ndarray, ...]:
        p = self.probability

        operators = [
            np.sqrt(1.0 - p) * np.eye(3, dtype=np.complex128)
        ]

        for basis_index in range(3):
            operator = np.zeros((3, 3), dtype=np.complex128)
            operator[2, basis_index] = np.sqrt(p)
            operators.append(operator)

        return tuple(operators)

    def _circuit_diagram_info_(
        self,
        args: cirq.CircuitDiagramInfoArgs,
    ) -> str:
        return f"ERASE(p={self.probability:g})"


def erasure_noise_channel(
    circuit: cirq.Circuit,
    targets: Sequence[cirq.Qid],
    probability: float | Sequence[float] = 0.1,
) -> tuple[cirq.Operation, ...]:
    """Append independent erasure channels in one new circuit moment.

    Args:
        circuit:
            Circuit to modify.

        targets:
            Distinct dimension-3 Qids to expose to erasure.
            Omit reference qubits unless they should also experience noise.

        probability:
            One probability shared by every target, or a sequence
            containing one probability per target.

    Returns:
        The operations appended to the circuit.

    Examples:
        Independent erasure with p = 0.1 on every physical qubit:

            erasure_noise_channel(circuit, q, probability=0.1)

        Certain erasure of the first physical qubit:

            erasure_noise_channel(
                circuit,
                targets=[q[0]],
                probability=1.0,
            )

        Different probabilities for each target:

            erasure_noise_channel(
                circuit,
                targets=q,
                probability=[0.1, 0.2, 0.0, 0.4],
            )

    Notes:
        This function does not preselect erased locations.

        Density-matrix simulation evaluates the ensemble of possible
        erasure patterns, rather than sampling a single pattern.

        The number of erasures is not fixed: each target undergoes
        independent erasure with its assigned probability.
    """
    if not isinstance(circuit, cirq.Circuit):
        raise TypeError("circuit must be a cirq.Circuit.")

    targets = _validate_qutrits(targets)

    if np.isscalar(probability):
        p = _validate_probability(probability)
        probabilities = (p,) * len(targets)
    else:
        try:
            probability_values = tuple(probability)
        except TypeError as exc:
            raise TypeError(
                "probability must be a real number or an iterable "
                "of real numbers."
            ) from exc

        if len(probability_values) != len(targets):
            raise ValueError(
                "Provide exactly one probability per target."
            )

        probabilities = tuple(
            _validate_probability(p)
            for p in probability_values
        )

    operations = tuple(
        ErasureChannel(p).on(target)
        for target, p in zip(targets, probabilities)
    )

    # All validation occurs before the circuit is modified.
    circuit.append(cirq.Moment(operations))

    return operations


# -------------------------------------------------------------------
# Qubit-to-qutrit state conversion
# -------------------------------------------------------------------

def embed_qubit_state(state: np.ndarray) -> np.ndarray:
    """Embed a qubit state vector or density matrix into qutrit space.

    Each qubit's |0> and |1> states map to the same qutrit basis states,
    with zero initial population in the erasure state |e>.

    Examples:
        Two-qubit vector:
            shape (4,) -> shape (9,)

        Two-qubit density matrix:
            shape (4, 4) -> shape (9, 9)

    Tensor-factor ordering is preserved.

    Args:
        state:
            A normalized state vector or a valid density matrix.
            Its dimension must be a power of two, at least two.

    Returns:
        The corresponding qutrit state vector or density matrix.

    This function does not append encoding ancillas. Add those
    separately, after the logical inputs in tensor-product order.
    """
    state = np.asarray(state, dtype=np.complex128)

    if state.ndim not in (1, 2):
        raise ValueError("State must be a vector or density matrix.")

    size = state.shape[0]

    if size < 2 or (size & (size - 1)) != 0:
        raise ValueError(
            "State dimension must be a power of two greater than or "
            "equal to two."
        )

    if not np.all(np.isfinite(state)):
        raise ValueError("State entries must be finite.")

    tolerance = 1e-10

    if state.ndim == 1:
        norm_squared = np.vdot(state, state)

        if not np.isclose(
            norm_squared,
            1.0,
            atol=tolerance,
            rtol=0,
        ):
            raise ValueError("State vector must be normalized.")

    else:
        if state.shape != (size, size):
            raise ValueError("Density matrix must be square.")

        if not np.allclose(
            state,
            state.conj().T,
            atol=tolerance,
            rtol=0,
        ):
            raise ValueError("Density matrix must be Hermitian.")

        if not np.isclose(
            np.trace(state),
            1.0,
            atol=tolerance,
            rtol=0,
        ):
            raise ValueError("Density matrix must have trace one.")

        # Symmetrize only for the numerical positivity check.
        hermitian_state = (state + state.conj().T) / 2

        if np.linalg.eigvalsh(hermitian_state).min() < -tolerance:
            raise ValueError(
                "Density matrix must be positive semidefinite."
            )

    number_of_qubits = size.bit_length() - 1

    # Convert binary basis indices to corresponding ternary indices.
    # For two qubits:
    #   00 -> 00, 01 -> 01, 10 -> 10, 11 -> 11
    # but their flattened indices change from [0, 1, 2, 3]
    # to [0, 1, 3, 4].
    binary_digits = np.unravel_index(
        np.arange(size),
        (2,) * number_of_qubits,
    )

    ternary_indices = np.ravel_multi_index(
        binary_digits,
        (3,) * number_of_qubits,
    )

    output_size = 3 ** number_of_qubits

    if state.ndim == 1:
        output = np.zeros(
            output_size,
            dtype=np.complex128,
        )
        output[ternary_indices] = state

    else:
        output = np.zeros(
            (output_size, output_size),
            dtype=np.complex128,
        )
        output[np.ix_(ternary_indices, ternary_indices)] = state

    return output