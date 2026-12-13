# Inspection and organization

## Scope

The supplied folder was a downloaded snapshot without `.git`, a README,
or dependency metadata. It contained six Python files, four notebooks,
seven saved PDFs, a figure checklist, and cached Python bytecode.

The reusable code is now an installable `petz_qsvt` package. The example,
notebooks, figures, and documentation have separate locations. The exact
old-to-new mapping is in [`file_moves.json`](file_moves.json). Cached
bytecode remains local and is ignored by Git.

## Source changes

- Updated imports for the package layout and added module and command-line
  entry points. `main.py` remains as a compatibility launcher.
- Converted `422_decoder.py` to `examples/decoder_422.py`: removed the
  notebook-only `!pip install cirq`, wrapped execution in `main()`, and
  replaced the IPython-only display with an SVG export. The circuit and
  twelve intermediate-state assertions are retained.
- Removed the unused `qualtran.bloqs.block_encoding.BlockEncoding` import
  from `circuit.ipynb`. No notebook calculation or saved output was changed.
- Moved all seven PDFs without changing their bytes. Retained both
  differently sourced fidelity PDFs instead of treating them as duplicates.
- Retained the comment-only utility module beside the exploratory notebook.

## Research caveats observed in the current notebook

Cell numbers below use zero-based positions in `circuit.ipynb`, including
Markdown cells. These calculations are preserved for review.

| Location | Finding and consequence |
| --- | --- |
| Cells 24–25 | Two variants compare against different baselines and save the same filename. Cell 25 uses the unencoded entanglement-fidelity baseline `(1 - 3p/4)^2`; cell 24 uses `(1 - p/2)^2`. Match the fidelity definition when comparing curves. |
| Cell 27 | Concatenates the two Kraus operators for each of four damping locations with unit weights. Each location's channel is trace preserving, so the combined completeness is `4I`. A uniform random-location mixture needs weights `1/4` per location, or Kraus amplitudes scaled by `1/2`. |
| Cells 29–30 | Both save `petz_p_gamma_heatmap.pdf`. Cell 29 plots fidelity; cell 30 plots `log(1 - F_code)` while retaining a fidelity colorbar label. Negative log-infidelity values are valid, but they must not be labeled as fidelity. |
| Cell 30 | The commented contour uses `F_gain` from cell 29 on a different grid. Recompute it for the current grid before enabling the contour. |
| Damping study | The recovery used in these cells is constructed for erasure. Evaluating it under extra damping does not make it the Petz map for the combined noise channel. |

The library constructs dense block encodings and optimizes phases over its
computed singular spectrum. Successful examples do not establish scalable
gate synthesis, correctness for arbitrary CSS codes, or an interval-wide
QSVT approximation guarantee. The inverse CSS encoder alone is not an
erasure recovery operation.

## Validation

See [`validation.md`](validation.md) for checks performed after organization.
The archived PDFs are not regenerated or scientifically validated by moving
them into this layout.
