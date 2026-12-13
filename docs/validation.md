# Validation after organization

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
| Saved figures | SHA-256 checks match all seven archived PDFs to the original snapshot. |
| Notebook preservation | All four notebooks match their originals as parsed JSON, except for removal of the single unused Qualtran import in `circuit.ipynb`. |
| Library preservation | `petz_recovery.py` and `qutrit_gates.py` are byte-identical to their originals. `css_codes.py` changes only its local gate import. The main example changes only imports and its module docstring. |
| Git configuration | Local branch is `main`; `origin` points to the requested GitHub repository. |

The initial simulation checks used an existing Python 3.12.11 environment
with Cirq Core 1.7.0, NumPy 2.5.5, and SciPy 1.18.1. The newly installed
local environment uses Python 3.14.3 with the same three package versions.

The notebook dependency extra and all notebook calculations were not rerun
as part of this organization. The checks above validate file preservation,
packaging, and the two example executions; they do not resolve the research
caveats in [`inspection.md`](inspection.md) or validate the archived plots.
