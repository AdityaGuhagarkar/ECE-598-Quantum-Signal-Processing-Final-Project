"""Verify both erasure branches and export the [[4,2,2]] decoder circuit.

Adapted from the original Colab export:
https://colab.research.google.com/drive/18BZaL-AY4phlsURxIDfY-tqvCgVBTVWw
"""

from pathlib import Path

import cirq
import numpy as np
from cirq.contrib.svg import SVGCircuit


def main():
    C, Cp, q2, q3, q4 = wires = cirq.LineQubit.range(5)
    physical = [Cp, q2, q3, q4]

    # Encoder from the paper: |0,u,v,0> -> encoded |u,v>.
    encoder = cirq.Circuit(
        cirq.H(Cp),
        cirq.CNOT(q2, q4), cirq.CNOT(q3, q4),
        cirq.CNOT(Cp, q2), cirq.CNOT(Cp, q3), cirq.CNOT(Cp, q4),
    )
    matrix = encoder.unitary(qubit_order=physical)
    U = cirq.MatrixGate(matrix, name="U")
    U_dag = cirq.MatrixGate(matrix.conj().T, name="U†")

    def flip_00(a, b):
        return [cirq.X(a), cirq.X(b), cirq.CZ(a, b), cirq.X(a), cirq.X(b)]

    bell = [cirq.H(C), cirq.CNOT(C, Cp)]
    stages = [
        ("EPR", bell),
        ("W", [U_dag(*physical)]),
        ("S_t", flip_00(Cp, q4)),
        ("W†", [U(*physical)]),
        ("S_s", [*cirq.inverse(bell), *flip_00(C, Cp), *bell]),
        ("final W", [U_dag(*physical)]),
    ]

    psi = np.array([1, 0, 0, 1j]) / np.sqrt(2)
    sim = cirq.Simulator(dtype=np.complex128)

    for b in (0, 1):
        # In q2,q3,q4 order, phi_0 uses 000,011,101,110.
        # For phi_1, complement all three bits.
        phi = np.zeros(8, dtype=complex)
        phi[np.array([0, 3, 5, 6]) ^ (7 * b)] = psi
        state = np.kron([1, 0, 0, 0], phi)  # |00> on C,C' before EPR

        print(f"\nBranch b = {b}")
        for label, gates in stages:
            state = sim.simulate(cirq.Circuit(gates), qubit_order=wires,
                                 initial_state=state).final_state_vector

            # Match the register order used in the paper's equations.
            if label in ("W", "S_t", "final W"):
                shown = state.reshape([2] * 5).transpose(1, 4, 0, 2, 3).ravel()
                order = "B1 B2 C A1 A2"
            else:
                shown = state
                order = "C C' q2 q3 q4"

            print(f"{label:7} [{order}]  {cirq.dirac_notation(shown, decimals=3)}")

        # In B,C,A order the paper predicts exactly -|00>|b>|psi>.
        expected = np.kron(np.eye(8)[b], -psi)
        print("Matches paper:", np.allclose(shown, expected))

    circuit = cirq.Circuit()
    for label, gates in stages:
        block = cirq.Circuit(gates)
        header = cirq.Moment(cirq.I(C).with_tags(label))
        circuit += cirq.Circuit(header) + block

    names = dict(zip(wires, map(cirq.NamedQubit, ["C", "C′", "q2", "q3", "q4"])))
    diagram = circuit.transform_qubits(names)
    output = Path(__file__).resolve().parents[1] / "figures" / "generated" / "decoder_422.svg"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(SVGCircuit(diagram)._repr_svg_(), encoding="utf-8")
    print(f"Circuit diagram saved to {output}")

    # A logical input with four distinct amplitudes, including relative phases.
    psi = np.array([1, 2j, -3, 4j]) / np.sqrt(30)
    psi_X = psi[::-1]  # (X ⊗ X)|psi>

    def ket(bits):
        return np.eye(2 ** len(bits))[int(bits, 2)]

    def term(bits, state):
        return np.kron(ket(bits), state)

    # Survivor branches from the paper, in q2,q3,q4 order.
    phi0 = np.zeros(8, dtype=complex)
    phi0[[0, 3, 5, 6]] = psi
    phi1 = phi0[::-1]
    codeword = (term("0", phi0) + term("1", phi1)) / np.sqrt(2)

    # Paper's states after the first W, in B1,B2,C,A1,A2 order.
    omega0 = (term("000", psi) + term("100", psi)
              + term("011", psi_X) - term("111", psi_X)) / 2
    omega1 = (term("010", psi_X) + term("110", psi_X)
              + term("001", psi) - term("101", psi)) / 2

    for b, phi, omega in [(0, phi0, omega0), (1, phi1, omega1)]:
        target = term(f"00{b}", psi)
        zeta = ((term("11", phi0) - term("01", phi1)) if b == 0 else
                (term("00", phi1) - term("10", phi0))) / np.sqrt(2)

        expected = {
            "EPR":     (term("00", phi) + term("11", phi)) / np.sqrt(2),
            "W":       omega,
            "S_t":     omega - target,   # +½ target becomes −½ target
            "W†":      zeta,
            "S_s":     -term(str(b), codeword),
            "final W": -target,
        }

        state = term("00", phi)
        for label, gates in stages:
            state = sim.simulate(cirq.Circuit(gates), qubit_order=wires,
                                 initial_state=state).final_state_vector

            # Compare in the register order used by this particular equation.
            actual = state
            if label in ("W", "S_t", "final W"):
                actual = state.reshape([2] * 5).transpose(1, 4, 0, 2, 3).ravel()

            np.testing.assert_allclose(actual, expected[label], atol=1e-10, rtol=0,
                                       err_msg=f"Mismatch at b={b}, stage {label}")
            print(f"b={b}  {label:7}  PASS")

if __name__ == "__main__":
    main()
