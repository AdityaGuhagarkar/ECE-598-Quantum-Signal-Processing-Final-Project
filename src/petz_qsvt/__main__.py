"""Run the [[4,2,2]] exact-Petz and dense QSVT recovery example."""

import cirq
import numpy as np

from .css_codes import (
    CSSCode,
    embed_qubit_state,
    erasure_noise_channel,
)
from .petz_recovery import PetzRecovery


def main():
    code = CSSCode(n=4, k=2, d=2)

    q = tuple(cirq.LineQid.range(code.n, dimension=3))

    # Keep the noise description separate so the same channel is used
    # both to derive recovery and to run the experiment.
    encoder = code.encoding_circuit(q)

    noise = cirq.Circuit()

    erasure_noise_channel(
        noise,
        targets=[q[0]],
        probability=1.0,
    )

    recovery = PetzRecovery.from_circuits(
        encoder,
        noise,
        q,
        logical_qubits=code.k,
        max_extended_dimension=1024,
    )

    # Number of QSVT iterations, not the CSS logical-qubit parameter k.
    angles = recovery.optimize_angles(
        iterations=2,
        restarts=8,
        seed=43,
    )

    print("QSVT angles:", angles)
    print("Recovery diagnostics:", recovery.diagnostics(angles))
    print(
        "Exact Petz entanglement fidelity:",
        recovery.exact_entanglement_fidelity(),
    )

    # Arbitrary normalized two-logical-qubit input.
    logical_state = np.array(
        [1, 1j, -0.5, 0.3],
        dtype=np.complex128,
    )
    logical_state /= np.linalg.norm(logical_state)

    # Exact baseline.
    noisy_state = recovery.encode_and_noise(logical_state)
    exact_logical_state = recovery.exact_recover(noisy_state)

    exact_fidelity = np.real(
        logical_state.conj() @ exact_logical_state @ logical_state
    )

    # Build the actual encoding -> noise -> QSVT recovery circuit.
    circuit = cirq.Circuit()

    code.encoder(circuit, q)

    for moment in noise:
        circuit.append(moment)

    layout = recovery.append_qsvt(
        circuit,
        q,
        angles=angles,
    )

    # Do NOT call code.decoder() here:
    # PetzRecovery already maps back to logical information.
    print("\nCircuit:")
    print(circuit)

    # First k physical qutrits contain the logical input.
    logical_qutrit_state = embed_qubit_state(logical_state)

    physical_ancillas = np.zeros(
        3 ** (code.n - code.k),
        dtype=np.complex128,
    )
    physical_ancillas[0] = 1

    physical_initial_state = np.kron(
        logical_qutrit_state,
        physical_ancillas,
    )

    # Ordering: flag, environment, physical qutrits.
    # Initialize both QSVT auxiliary registers to |0>.
    auxiliary_state = np.zeros(
        layout["flag"].dimension
        * layout["environment"].dimension,
        dtype=np.complex128,
    )
    auxiliary_state[0] = 1

    initial_state = np.kron(
        auxiliary_state,
        physical_initial_state,
    )

    simulator = cirq.DensityMatrixSimulator(
        dtype=np.complex128,
    )

    result = simulator.simulate(
        circuit,
        initial_state=initial_state,
        qubit_order=layout["qubit_order"],
    )

    recovered_state = recovery.reduced_logical_state(
        result.final_density_matrix,
    )

    approximate_fidelity = np.real(
        logical_qutrit_state.conj()
        @ recovered_state
        @ logical_qutrit_state
    )

    print("\nLogical output registers:", layout["logical_output"])
    print("Discarded registers:", layout["discard"])
    print("Exact Petz state fidelity:", float(exact_fidelity))
    print("QSVT recovery state fidelity:", float(approximate_fidelity))
    print("Recovered-state trace:", float(np.trace(recovered_state).real))


if __name__ == "__main__":
    main()