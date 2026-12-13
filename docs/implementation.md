# Implementation Notes

## Code and Registers

The library implements the `[[4,2,2]]` CSS code with stabilizer generators
`XXXX` and `ZZZZ`. Each physical qubit is represented as a qutrit with
computational states `|0>` and `|1>` and an erasure flag `|e> = |2>`.

Before encoding, the first two physical qutrits hold the logical input and
the remaining two are initialized to `|0>`. The exact and dense QSVT Petz
implementations return the two-qubit logical information directly. The
QSVT flag, environment, and remaining physical registers are discarded
when computing the reduced logical output.

## Fidelity Metrics

State fidelity for a pure logical input is `F = <psi|rho_out|psi>`.
The state-fidelity comparison uses the unencoded two-qubit baseline
`(1 - p/2)^2`.

Entanglement fidelity evaluates the recovered logical channel relative
to a maximally entangled logical-reference state. The unencoded two-qubit
baseline under independent erasure is `(1 - 3p/4)^2`.

The two comparisons have separate filenames in the [figure index](../figures/README.md).
In iteration plots, `k` counts reflection pairs. The code itself encodes
two logical qubits.

## Noise Models

The erasure comparison averages over independent erasure patterns at
physical erasure probability `p`. The heatmap evaluates erasure-derived
Petz recovery with additional independent amplitude damping at rate
`gamma`. The spectrum and iteration comparison constructs noise-adapted
recovery for the amplitude-damping channel.

## Execution

`python -m petz_qsvt` runs the dense exact-Petz and QSVT simulation.
`python examples/decoder_422.py` checks both erasure branches and twelve
intermediate-state identities and exports the decoder circuit.
The [validation report](validation.md) records these execution checks.
