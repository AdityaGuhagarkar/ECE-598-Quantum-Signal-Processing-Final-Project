# ECE 598: Quantum Signal Processing Final Project

## Petz Recovery for Quantum Erasure Correction

This project studies quantum erasure recovery for the `[[4,2,2]]` CSS code
using exact Petz recovery and polar quantum singular value transformation
(QSVT). Circuit demonstrations compare stabilizer, direct Petz, and
polar-QSVT recovery at the logical output.

In the Cirq simulations, physical qubits are represented as qutrits with
basis states `|0⟩`, `|1⟩`, and the erasure flag `|e⟩ = |2⟩`.

## Installation

Requires **Python 3.11 or later**. From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

The core dependencies are Cirq Core, NumPy, and SciPy. To use the research
notebooks, install the additional dependencies:

```bash
python -m pip install -e '.[notebooks]'
```

## Running the Examples

Run the encoding, erasure, and recovery simulation:

```bash
python -m petz_qsvt
```

The example encodes two logical qubits, erases the first physical qutrit,
and constructs recovery from the encoding-plus-noise channel. It prints
the circuit, exact and QSVT recovery fidelities, and numerical diagnostics.

Verify the decoder's intermediate states for both erasure branches:

```bash
python examples/decoder_422.py
```

This runs twelve stage assertions and saves the circuit diagram to
`figures/generated/decoder_422.svg`.

## Repository Structure

```text
src/petz_qsvt/           CSS encoding, erasure channels, and Petz/QSVT recovery
examples/               Decoder verification and circuit export
notebooks/              Derivations, numerical studies, and circuit comparisons
notebooks/exploratory/  Preliminary calculations
figures/archived/       Saved PDF figures
figures/generated/      Generated circuit diagrams and local outputs
docs/                   Technical notes and validation records
pyproject.toml          Package configuration and dependencies
```

## Notebooks

Launch JupyterLab from the activated environment:

```bash
jupyter lab
```

| Notebook | Purpose |
| --- | --- |
| [`Adi_QEC.ipynb`](notebooks/Adi_QEC.ipynb) | Compare stabilizer, direct Petz, and polar-QSVT recovery using logical Bell pairs. |
| [`circuit.ipynb`](notebooks/circuit.ipynb) | CSS derivations, erasure-pattern fidelities, damping studies, and QSVT plots. |
| [`ali_petz_recovery.ipynb`](notebooks/ali_petz_recovery.ipynb) | Self-contained qutrit circuit prototype. |

Run cells in order using the project environment. Skip notebook `%pip`
cells if dependencies are already installed. Some plotting cells reuse
output filenames; use distinct filenames when saving multiple variants.

## Scope and Validation

The reusable library supports the `[[4,2,2]]` code. Its QSVT implementation
uses dense matrix gates and numerical phase optimization for small-system
simulation; elementary-gate synthesis and global optimization guarantees
are outside its scope. Petz recovery returns logical information directly.

The damping studies evaluate erasure-derived recovery under additional
noise. Metric conventions, channel-normalization issues, and plot-label
corrections needed in the exploratory notebook are recorded in the
[technical notes](docs/inspection.md). Execution checks are recorded in
the [validation report](docs/validation.md), and saved PDFs are indexed in
the [figure archive](figures/README.md).

## Acknowledgments

Based on the original
[ECE-598-Petz-QSVT project](https://github.com/NolanHeffner/ECE-598-Petz-QSVT).
The decoder example also retains its original Colab source reference.
