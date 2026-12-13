# Result Plots

Current results for the `[[4,2,2]]` CSS code.

| Plot | Description |
| --- | --- |
| [State fidelity versus erasure probability](petz_state_fidelity_vs_p.pdf) | Direct Petz recovery compared with the unencoded two-qubit state-fidelity baseline. |
| [Entanglement fidelity versus erasure probability](petz_entanglement_fidelity_vs_p.pdf) | Direct Petz recovery compared with the unencoded two-qubit entanglement-fidelity baseline. |
| [Erasure and amplitude-damping heatmap](petz_erasure_damping_heatmap.pdf) | Expected entanglement fidelity versus erasure probability and damping rate. |
| [Direct Petz and polar-QSVT](direct_vs_polar_k_steps.pdf) | Expected entanglement fidelity for different numbers of reflection pairs. |
| [OAA and fixed-point QSVT](oaa_vs_fixed_point_qsvt.pdf) | Single-erasure entanglement fidelity versus the number of reflection pairs. |
| [Direct Petz and fixed-point polar-QSVT](direct_vs_fixed_point_polar_qsvt.pdf) | Expected entanglement fidelity versus erasure probability for different iteration counts. |
| [Damping spectrum and noise-adapted recovery](ad_spectrum_and_qsvt_vs_oaa.pdf) | Singular-value spectra and recovery fidelity for amplitude damping at `gamma = 0.2`. |

State fidelity and entanglement fidelity are reported separately, with
their corresponding unencoded baselines. Definitions are given in the
[implementation notes](../docs/implementation.md).

Run `python examples/decoder_422.py` from the project root to export the
decoder circuit to `generated/decoder_422.svg`.
