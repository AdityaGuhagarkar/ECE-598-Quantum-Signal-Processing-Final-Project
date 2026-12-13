# Validation

Checked on December 13, 2026.

| Check | Result |
| --- | --- |
| Python syntax | All eight current Python files parse successfully. |
| Package configuration | `pyproject.toml` parses; an editable wheel builds and installs in the new local `.venv`. |
| Dependency consistency | `.venv/bin/python -m pip check`: no broken requirements. |
| Installed command | `.venv/bin/petz-qsvt` completes successfully and reproduces the main example's fidelities in the new environment. |
| Main recovery example | Exact Petz entanglement fidelity, exact state fidelity, and QSVT state fidelity are `0.9999999999999998`; recovered-state trace is `0.9999999999999999`. |
| Decoder verification | Both branch comparisons return `True`; all twelve intermediate-state assertions pass at absolute tolerance `1e-10`. |
| Circuit export | `examples/decoder_422.py` produces `figures/generated/decoder_422.svg`. |
| Result plots | All seven current PDFs render successfully. SHA-256 checks confirm their contents are unchanged by the figure-layout cleanup. |
| Git configuration | Local branch is `main`; `origin` points to the requested GitHub repository. |

The initial simulation checks used an existing Python 3.12.11 environment
with Cirq Core 1.7.0, NumPy 2.5.5, and SciPy 1.18.1. The newly installed
local environment uses Python 3.14.3 with the same three package versions.

The execution checks cover package installation, the default recovery
example, and the decoder's intermediate-state assertions. The current
plots are indexed in [`figures/README.md`](../figures/README.md).
