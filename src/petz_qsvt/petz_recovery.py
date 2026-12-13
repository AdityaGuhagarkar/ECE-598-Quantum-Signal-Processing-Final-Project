"""Exact and QSVT-based Petz recovery for small Cirq simulations.

The channel E includes both encoding and noise:

    E_i : logical qubit space -> physical qutrit space

For a full-rank logical reference state sigma:

    R_i = sqrt(sigma) E_i† E(sigma)^(-1/2)

The weighted stacked adjoint is:

    A = stack_i(sqrt(sigma) E_i†)

Its polar factor is the stacked Petz recovery operator.

This implementation constructs a dense unitary block encoding of A
and applies alternating source/target projector phases.

Important:
    * This is not an efficient elementary-gate synthesis.
    * Recovery returns logical information directly; do not append the
      ordinary CSS decoder afterward.
    * QSVT auxiliary registers must initially be |0>.
    * Only small systems are practical.
"""

from __future__ import annotations

from collections.abc import Sequence
from numbers import Integral

import cirq
import numpy as np
from scipy.optimize import minimize


__all__ = ["PetzRecovery"]


# -------------------------------------------------------------------
# Numerical helpers
# -------------------------------------------------------------------

def _integer(name, value, minimum=1):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer.")

    value = int(value)

    if value < minimum:
        raise ValueError(f"{name} must be at least {minimum}.")

    return value


def _computational_indices(number_of_qubits):
    """Binary logical basis embedded in a qutrit register."""
    digits = np.unravel_index(
        np.arange(2 ** number_of_qubits),
        (2,) * number_of_qubits,
    )

    return np.ravel_multi_index(
        digits,
        (3,) * number_of_qubits,
    )


def _density_matrix(state, dimension, tolerance=1e-10):
    """Validate a density matrix, or convert a normalized state vector."""
    state = np.asarray(state, dtype=np.complex128)

    if not np.all(np.isfinite(state)):
        raise ValueError("State entries must be finite.")

    if state.shape == (dimension,):
        if not np.isclose(
            np.vdot(state, state), 1.0, atol=tolerance, rtol=0
        ):
            raise ValueError("State vector must be normalized.")

        return np.outer(state, state.conj())

    if state.shape != (dimension, dimension):
        raise ValueError(
            f"Expected a vector of length {dimension} or a "
            f"{dimension}-by-{dimension} density matrix."
        )

    if not np.allclose(
        state, state.conj().T, atol=tolerance, rtol=0
    ):
        raise ValueError("Density matrix must be Hermitian.")

    if not np.isclose(
        np.trace(state), 1.0, atol=tolerance, rtol=0
    ):
        raise ValueError("Density matrix must have trace one.")

    state = (state + state.conj().T) / 2

    if np.linalg.eigvalsh(state).min() < -tolerance:
        raise ValueError("Density matrix must be positive semidefinite.")

    return state


def _positive_square_root(matrix):
    """Square root of a positive semidefinite matrix."""
    matrix = (matrix + matrix.conj().T) / 2
    values, vectors = np.linalg.eigh(matrix)

    if values.min() < -1e-8:
        raise ValueError("Matrix is not positive semidefinite.")

    return (
        vectors * np.sqrt(np.clip(values, 0.0, None))
    ) @ vectors.conj().T


def _apply_local_operator(matrix, operator, axes, shape):
    """Apply a local operator to the physical rows of a rectangular matrix.

    matrix has shape:
        (product(shape), logical_dimension)
    """
    axes = tuple(axes)
    remaining = tuple(i for i in range(len(shape)) if i not in axes)

    permutation = axes + remaining + (len(shape),)

    tensor = matrix.reshape(
        tuple(shape) + (matrix.shape[1],)
    )
    tensor = tensor.transpose(permutation)

    local_dimension = int(np.prod([shape[i] for i in axes]))
    transformed = operator @ tensor.reshape(local_dimension, -1)

    transformed = transformed.reshape(tensor.shape)
    transformed = transformed.transpose(np.argsort(permutation))

    return transformed.reshape(matrix.shape)


def _compress_kraus(operators, tolerance):
    """Remove redundant Kraus operators using a thin SVD.

    Singular values below the numerical tolerance are discarded.
    """
    shape = operators[0].shape

    stacked = np.column_stack([
        operator.reshape(-1) for operator in operators
    ])

    left, singular_values, _ = np.linalg.svd(
        stacked,
        full_matrices=False,
    )

    keep = singular_values > tolerance * singular_values[0]

    return tuple(
        (left[:, i] * singular_values[i]).reshape(shape)
        for i in np.flatnonzero(keep)
    )


# -------------------------------------------------------------------
# Petz recovery
# -------------------------------------------------------------------

class PetzRecovery:
    """Construct Petz recovery from logical-to-physical Kraus operators.

    Args:
        channel_kraus:
            Kraus operators for encoding followed by noise.
            Each has shape (3**n, 2**k).

        n:
            Number of physical qutrits.

        k:
            Number of logical qubits.

        sigma:
            Full-rank logical reference density matrix.
            Defaults to I / 2**k.

        tolerance:
            Numerical threshold for rank/support calculations.

        max_extended_dimension:
            Maximum dimension of the dense QSVT unitary.
            This guards against accidentally allocating huge matrices.

    Logical output:
        The first k physical qutrits contain the recovered logical state.

    Discarded output:
        The remaining physical qutrits, flag register, and recovery
        environment register.
    """

    def __init__(
        self,
        channel_kraus: Sequence[np.ndarray],
        *,
        n: int,
        k: int,
        sigma: np.ndarray | None = None,
        tolerance: float = 1e-12,
        max_extended_dimension: int = 1024,
    ):
        self.n = _integer("n", n)
        self.k = _integer("k", k)

        if self.k > self.n:
            raise ValueError("k cannot exceed n.")

        if not np.isfinite(tolerance) or not 0 < tolerance < 1:
            raise ValueError("tolerance must be finite and in (0, 1).")

        self.tolerance = float(tolerance)
        self.max_extended_dimension = _integer(
            "max_extended_dimension",
            max_extended_dimension,
        )

        self.logical_dimension = 2 ** self.k
        self.physical_dimension = 3 ** self.n
        self.logical_qutrit_dimension = 3 ** self.k
        self.ancilla_dimension = 3 ** (self.n - self.k)

        operators = tuple(
            np.asarray(operator, dtype=np.complex128)
            for operator in channel_kraus
        )

        if not operators:
            raise ValueError("At least one channel Kraus operator is required.")

        expected_shape = (
            self.physical_dimension,
            self.logical_dimension,
        )

        for operator in operators:
            if operator.shape != expected_shape:
                raise ValueError(
                    f"Every channel Kraus operator must have shape "
                    f"{expected_shape}."
                )

            if not np.all(np.isfinite(operator)):
                raise ValueError("Kraus entries must be finite.")

        completeness = sum(
            operator.conj().T @ operator
            for operator in operators
        )

        if not np.allclose(
            completeness,
            np.eye(self.logical_dimension),
            atol=1e-9,
            rtol=0,
        ):
            raise ValueError("Channel Kraus operators are not trace preserving.")

        self.channel_kraus = _compress_kraus(
            operators,
            self.tolerance,
        )

        if sigma is None:
            sigma = (
                np.eye(self.logical_dimension, dtype=np.complex128)
                / self.logical_dimension
            )

        self.sigma = _density_matrix(
            sigma,
            self.logical_dimension,
        )

        sigma_values = np.linalg.eigvalsh(self.sigma)

        if sigma_values.min() <= self.tolerance:
            raise ValueError(
                "sigma must be full rank at the chosen numerical tolerance."
            )

        self.sigma_inverse_norm = float(1.0 / sigma_values.min())
        self.sqrt_sigma = _positive_square_root(self.sigma)

        self.noisy_reference = sum(
            operator @ self.sigma @ operator.conj().T
            for operator in self.channel_kraus
        )

        # Paper: A = E_tilde_sigma†.
        self.weighted_adjoint = np.vstack([
            self.sqrt_sigma @ operator.conj().T
            for operator in self.channel_kraus
        ])

        left, values, right_adjoint = np.linalg.svd(
            self.weighted_adjoint,
            full_matrices=False,
        )

        keep = values > self.tolerance * values[0]

        self.singular_values = values[keep]
        self._left = left[:, keep]
        self._right_adjoint = right_adjoint[keep, :]

        # Exact polar factor: sign(A).
        petz_stack = self._left @ self._right_adjoint

        self.petz_kraus = tuple(
            petz_stack[
                i * self.logical_dimension:
                (i + 1) * self.logical_dimension
            ]
            for i in range(len(self.channel_kraus))
        )

        # Dense block-encoding data are constructed lazily.
        self._W = None

    @classmethod
    def from_circuits(
        cls,
        encoder: cirq.AbstractCircuit,
        noise: cirq.AbstractCircuit,
        qutrits: Sequence[cirq.Qid],
        *,
        logical_qubits: int,
        sigma: np.ndarray | None = None,
        tolerance: float = 1e-12,
        max_extended_dimension: int = 1024,
        max_kraus_terms: int = 4096,
    ) -> "PetzRecovery":
        """Build E from a unitary encoder and a Kraus-representable noise circuit.

        Input convention:
            First logical_qubits qutrits hold binary logical inputs.
            Remaining qutrits initially hold |0>.

        The noise circuit must describe the actual noise model used
        in the experiment. It must not contain measurements or
        classical controls.
        """
        q = tuple(qutrits)
        k = _integer("logical_qubits", logical_qubits)
        max_kraus_terms = _integer("max_kraus_terms", max_kraus_terms)

        if not q or len(set(q)) != len(q):
            raise ValueError("Provide nonempty, distinct qutrits.")

        if any(not isinstance(target, cirq.Qid) for target in q):
            raise TypeError("Every target must be a Cirq Qid.")

        if any(target.dimension != 3 for target in q):
            raise ValueError("Every physical target must have dimension 3.")

        n = len(q)

        if k > n:
            raise ValueError("logical_qubits cannot exceed the physical count.")

        if not encoder.all_qubits().issubset(set(q)):
            raise ValueError("Encoder uses targets outside the physical block.")

        if not noise.all_qubits().issubset(set(q)):
            raise ValueError("Noise uses targets outside the physical block.")

        # Circuit.unitary raises if the encoder is not unitary.
        unitary = encoder.unitary(qubit_order=q)

        input_indices = (
            _computational_indices(k) * 3 ** (n - k)
        )

        # Encoding isometry V = U (I_logical ⊗ |0...0>).
        operators = (unitary[:, input_indices],)

        positions = {target: i for i, target in enumerate(q)}

        for operation in noise.all_operations():
            if (
                cirq.is_measurement(operation)
                or isinstance(operation, cirq.ClassicallyControlledOperation)
            ):
                raise ValueError(
                    "Noise circuit cannot contain measurements or "
                    "classically controlled operations."
                )

            local_kraus = cirq.kraus(operation, default=None)

            if local_kraus is None:
                raise ValueError(
                    f"Operation has no known Kraus representation: {operation}"
                )

            if len(operators) * len(local_kraus) > max_kraus_terms:
                raise MemoryError(
                    "Too many intermediate Kraus terms. Use a smaller noise "
                    "model or supply compressed channel Kraus operators."
                )

            axes = tuple(positions[target] for target in operation.qubits)

            updated = []

            for local_operator in local_kraus:
                for operator in operators:
                    candidate = _apply_local_operator(
                        operator,
                        np.asarray(local_operator, dtype=np.complex128),
                        axes,
                        (3,) * n,
                    )

                    if np.linalg.norm(candidate) > tolerance:
                        updated.append(candidate)

            if not updated:
                raise ValueError("Noise produced an empty numerical channel.")

            operators = _compress_kraus(updated, tolerance)

        return cls(
            operators,
            n=n,
            k=k,
            sigma=sigma,
            tolerance=tolerance,
            max_extended_dimension=max_extended_dimension,
        )

    # ---------------------------------------------------------------
    # Exact Petz baseline
    # ---------------------------------------------------------------

    def encode_and_noise(self, logical_state: np.ndarray) -> np.ndarray:
        """Evaluate E(rho) numerically."""
        rho = _density_matrix(
            logical_state,
            self.logical_dimension,
        )

        return sum(
            operator @ rho @ operator.conj().T
            for operator in self.channel_kraus
        )

    def exact_recover(self, physical_state: np.ndarray) -> np.ndarray:
        """Evaluate the support-defined exact Petz map.

        Returns a 2**k logical density matrix for states in E(sigma)'s
        support.

        Outside that support the original Petz map is trace
        non-increasing. This method does not silently renormalize it.
        """
        rho = _density_matrix(
            physical_state,
            self.physical_dimension,
        )

        return sum(
            operator @ rho @ operator.conj().T
            for operator in self.petz_kraus
        )

    def exact_entanglement_fidelity(self) -> float:
        """Entanglement fidelity of R_Petz o E for maximally mixed input."""
        total = sum(
            abs(np.trace(recovery @ channel)) ** 2
            for recovery in self.petz_kraus
            for channel in self.channel_kraus
        )

        return float(np.clip(
            total / self.logical_dimension ** 2,
            0.0,
            1.0,
        ))

    # ---------------------------------------------------------------
    # Dense unitary block encoding
    # ---------------------------------------------------------------

    def _prepare_block_encoding(self) -> None:
        if self._W is not None:
            return

        # At least dimension 2 so this is a valid nontrivial Cirq Qid.
        self.environment_dimension = max(
            2,
            len(self.channel_kraus),
        )

        block_dimension = (
            self.environment_dimension * self.physical_dimension
        )

        extended_dimension = 2 * block_dimension

        if extended_dimension > self.max_extended_dimension:
            raise MemoryError(
                f"Dense QSVT dimension would be {extended_dimension}; "
                f"limit is {self.max_extended_dimension}. "
                "Exact Petz calculations remain available. "
                "For larger systems, use a structured block encoding."
            )

        # alpha >= ||A|| makes A/alpha a contraction.
        self.alpha = float(self.singular_values.max())
        self.scaled_singular_values = np.clip(
            self.singular_values / self.alpha,
            0.0,
            1.0,
        )

        logical_indices = _computational_indices(self.k)

        # Register order:
        #   flag, environment, q[0], ..., q[n-1]
        #
        # Input source subspace:
        #   flag=0, environment=0, arbitrary physical state.
        #
        # Target subspace:
        #   flag=0, environment=i,
        #   first k qutrits in the binary logical subspace,
        #   remaining qutrits zero.
        self._source_indices = np.arange(self.physical_dimension)

        self._target_indices = np.concatenate([
            i * self.physical_dimension
            + logical_indices * self.ancilla_dimension
            for i in range(len(self.channel_kraus))
        ])

        block = np.zeros(
            (block_dimension, block_dimension),
            dtype=np.complex128,
        )

        block[np.ix_(
            self._target_indices,
            self._source_indices,
        )] = self.weighted_adjoint / self.alpha

        identity = np.eye(block_dimension, dtype=np.complex128)

        # Julia unitary dilation of the contraction block:
        #
        # W = [ B                  sqrt(I - B B†) ]
        #     [ sqrt(I - B† B)     -B†            ]
        #
        # Its selected source-to-target block is A/alpha.
        self._W = np.block([
            [
                block,
                _positive_square_root(
                    identity - block @ block.conj().T
                ),
            ],
            [
                _positive_square_root(
                    identity - block.conj().T @ block
                ),
                -block.conj().T,
            ],
        ])

        if not np.allclose(
            self._W.conj().T @ self._W,
            np.eye(extended_dimension),
            atol=1e-7,
            rtol=0,
        ):
            raise ArithmeticError("Numerical block encoding is not unitary.")

    # ---------------------------------------------------------------
    # Phase evaluation and optimization
    # ---------------------------------------------------------------

    @staticmethod
    def _validate_angles(angles) -> np.ndarray:
        angles = np.asarray(angles, dtype=float)

        if angles.ndim != 1 or len(angles) % 2:
            raise ValueError("angles must be a one-dimensional sequence of 2m phases.")

        if not np.all(np.isfinite(angles)):
            raise ValueError("Angles must be finite.")

        return angles

    def polynomial_values(self, angles) -> np.ndarray:
        """Evaluate p_theta(x) with the same phase order as the circuit.

        Each singular-value sector is two dimensional.

        Initial search state:
            s = (x, sqrt(1-x**2))

        Each iteration applies:
            target phase, then source-state phase.
        """
        self._prepare_block_encoding()
        angles = self._validate_angles(angles)

        x = self.scaled_singular_values
        source = np.column_stack([
            x,
            np.sqrt(np.clip(1.0 - x * x, 0.0, 1.0)),
        ]).astype(np.complex128)

        state = source.copy()

        for target_angle, source_angle in angles.reshape(-1, 2):
            state[:, 0] *= np.exp(1j * target_angle)

            overlap = np.sum(source.conj() * state, axis=1)

            state += (
                (np.exp(1j * source_angle) - 1.0)
                * source
                * overlap[:, None]
            )

        return state[:, 0]

    def diagnostics(self, angles) -> dict[str, float]:
        """Paper's spectrum-weighted loss and composite-channel bound."""
        p = self.polynomial_values(angles)

        overlap = np.sum(self.singular_values ** 2 * p)
        loss = float(np.clip(1.0 - abs(overlap) ** 2, 0.0, 1.0))

        # Half diamond distance is at most one.
        bound = min(
            1.0,
            np.sqrt(self.sigma_inverse_norm * loss),
        )

        return {
            "alpha": self.alpha,
            "minimum_scaled_singular_value":
                float(self.scaled_singular_values.min()),
            "weighted_loss": loss,
            "half_diamond_distance_upper_bound": float(bound),
        }

    def optimize_angles(
        self,
        iterations: int,
        *,
        restarts: int = 8,
        seed: int | None = None,
        maxiter: int = 1000,
    ) -> np.ndarray:
        """Numerically minimize the spectrum-weighted coherent loss.

        This is local numerical optimization with multiple starts.
        It does not certify a global optimum or an interval-wide
        polynomial approximation.
        """
        iterations = _integer("iterations", iterations, minimum=0)
        restarts = _integer("restarts", restarts)
        maxiter = _integer("maxiter", maxiter)

        self._prepare_block_encoding()

        if iterations == 0:
            return np.empty(0, dtype=float)

        rng = np.random.default_rng(seed)
        number_of_angles = 2 * iterations
        weights = self.singular_values ** 2

        def objective(angles):
            overlap = np.sum(weights * self.polynomial_values(angles))
            return float(np.clip(
                1.0 - abs(overlap) ** 2,
                0.0,
                1.0,
            ))

        best_angles = np.full(number_of_angles, np.pi)
        best_loss = objective(best_angles)

        for attempt in range(restarts):
            initial = (
                best_angles.copy()
                if attempt == 0
                else rng.uniform(-np.pi, np.pi, number_of_angles)
            )

            result = minimize(
                objective,
                initial,
                method="L-BFGS-B",
                options={
                    "maxiter": maxiter,
                    "ftol": 1e-14,
                    "gtol": 1e-9,
                },
            )

            candidate_loss = objective(result.x)

            if candidate_loss < best_loss:
                best_loss = candidate_loss
                best_angles = result.x.copy()

        return (best_angles + np.pi) % (2 * np.pi) - np.pi

    # ---------------------------------------------------------------
    # Circuit construction
    # ---------------------------------------------------------------

    def append_qsvt(
        self,
        circuit: cirq.Circuit,
        qutrits: Sequence[cirq.Qid],
        *,
        angles: Sequence[float],
        flag: cirq.Qid | None = None,
        environment: cirq.Qid | None = None,
        auxiliary_prefix: str = "petz",
    ) -> dict:
        """Append the full unitary QSVT recovery sequence.

        Auxiliary registers must initially be |0> and uncorrelated
        with the physical block.

        New auxiliary Qids are created if not supplied. Their initial
        |0> states are supplied by the simulator's initial state.

        No measurement, postselection, or final CSS decoder is added.

        To obtain the recovery channel, retain qutrits[:k] and trace
        out all other registers.
        """
        if not isinstance(circuit, cirq.Circuit):
            raise TypeError("circuit must be a cirq.Circuit.")

        q = tuple(qutrits)

        if len(q) != self.n or len(set(q)) != self.n:
            raise ValueError(f"Provide exactly {self.n} distinct physical qutrits.")

        if any(not isinstance(target, cirq.Qid) for target in q):
            raise TypeError("Every physical target must be a Cirq Qid.")

        if any(target.dimension != 3 for target in q):
            raise ValueError("Every physical target must have dimension 3.")

        angles = self._validate_angles(angles)
        self._prepare_block_encoding()

        if flag is None:
            flag = cirq.NamedQid(
                f"{auxiliary_prefix}_flag",
                dimension=2,
            )

            if flag in circuit.all_qubits():
                raise ValueError(
                    "Generated flag already exists. Use another auxiliary_prefix."
                )

        if environment is None:
            environment = cirq.NamedQid(
                f"{auxiliary_prefix}_environment",
                dimension=self.environment_dimension,
            )

            if environment in circuit.all_qubits():
                raise ValueError(
                    "Generated environment already exists. "
                    "Use another auxiliary_prefix."
                )

        if not isinstance(flag, cirq.Qid) or flag.dimension != 2:
            raise ValueError("flag must be a dimension-2 Cirq Qid.")

        if (
            not isinstance(environment, cirq.Qid)
            or environment.dimension != self.environment_dimension
        ):
            raise ValueError(
                "environment has the wrong dimension; expected "
                f"{self.environment_dimension}."
            )

        registers = (flag, environment) + q

        if len(set(registers)) != len(registers):
            raise ValueError("All physical and auxiliary targets must be distinct.")

        qid_shape = tuple(target.dimension for target in registers)

        # Explicitly name both directions so inverse operations do not
        # lose their diagram labels.
        W_gate = cirq.MatrixGate(
            self._W,
            qid_shape=qid_shape,
            name="W",
        )
        W_dagger_gate = cirq.MatrixGate(
            self._W.conj().T,
            qid_shape=qid_shape,
            name="W†",
        )

        operations = [W_gate.on(*registers)]

        dimension = self._W.shape[0]

        for target_angle, source_angle in angles.reshape(-1, 2):
            target_diagonal = np.ones(dimension, dtype=np.complex128)
            target_diagonal[self._target_indices] = np.exp(1j * target_angle)

            source_diagonal = np.ones(dimension, dtype=np.complex128)
            source_diagonal[self._source_indices] = np.exp(1j * source_angle)

            target_gate = cirq.MatrixGate(
                np.diag(target_diagonal),
                qid_shape=qid_shape,
                name=f"Zt({target_angle:.3f})",
            )

            source_gate = cirq.MatrixGate(
                np.diag(source_diagonal),
                qid_shape=qid_shape,
                name=f"Ps({source_angle:.3f})",
            )

            # Chronological order:
            #
            # Zt -> W† -> Ps -> W
            #
            # Therefore the matrix action is:
            # (W Ps W†) Zt = Zs Zt.
            operations.extend([
                target_gate.on(*registers),
                W_dagger_gate.on(*registers),
                source_gate.on(*registers),
                W_gate.on(*registers),
            ])

        # Validate/build everything before modifying the circuit.
        for operation in operations:
            circuit.append(cirq.Moment([operation]))

        return {
            "flag": flag,
            "environment": environment,
            "qubit_order": registers,
            "logical_output": q[:self.k],
            "discard": (flag, environment) + q[self.k:],
            "diagnostics": self.diagnostics(angles),
        }

    def reduced_logical_state(
        self,
        final_density_matrix: np.ndarray,
    ) -> np.ndarray:
        """Trace out auxiliaries and physical ancillas.

        Required simulator ordering:
            flag, environment, q[0], ..., q[n-1]

        Returns a 3**k-by-3**k logical qutrit density matrix.

        Finite-accuracy recovery can have population in logical erasure
        states. This method preserves that population rather than
        renormalizing the computational block.
        """
        self._prepare_block_encoding()

        expected_dimension = (
            2 * self.environment_dimension * self.physical_dimension
        )

        rho = np.asarray(
            final_density_matrix,
            dtype=np.complex128,
        )

        if rho.shape != (expected_dimension, expected_dimension):
            raise ValueError("Density matrix has the wrong extended dimension.")

        tensor = rho.reshape(
            2,
            self.environment_dimension,
            self.logical_qutrit_dimension,
            self.ancilla_dimension,
            2,
            self.environment_dimension,
            self.logical_qutrit_dimension,
            self.ancilla_dimension,
        )

        # Match and sum flag, environment, and physical-ancilla indices.
        return np.einsum("feabfecb->ac", tensor)