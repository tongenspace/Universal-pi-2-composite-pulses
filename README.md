# Universal $\pi/2$ composite pulses: code and data

Code and archived data accompanying **Universal $\pi/2$ composite pulses** by Hristo G. Tonchev, Peter Chernev, Andon A. Rangelov, and Nikolay V. Vitanov.

All theoretical figures, catalog checks, experimental figures, model-to-hardware overlays, and calibration plots can be reproduced from the files in this repository.

## Repository layout

| Folder | Contents | Main entry point |
|---|---|---|
| [`theory/`](theory/) | Phase catalog (Tables III–V), square-pulse contours (Figs. 1–2), two- and five-level DRAG simulations (Fig. 3), and full-catalog checks (Appendix A) | [`theory/notebooks/`](theory/notebooks/) |
| [`experiment/`](experiment/) | Twelve archived IQM Garnet jobs, per-qubit and ensemble CSVs, validation panels (Figs. 4–5), and per-qubit plots (`individual_qubits/`) | [`experiment/process_iqm_data.ipynb`](experiment/process_iqm_data.ipynb) |
| [`model_vs_hardware/`](model_vs_hardware/) | Zero-fit five-level DRAG comparison with all 72 measured curves (Appendix C, Fig. 6, Table II) and Section V summary statistics | [`model_vs_hardware/reproduce.py`](model_vs_hardware/reproduce.py) |
| [`calibration/`](calibration/) | Two IQM Garnet quality-metric snapshots (5 and 15 September 2026) and single-qubit calibration plots | [`calibration/garnet_single_qubit_calibration.ipynb`](calibration/garnet_single_qubit_calibration.ipynb) |

## Setup

Python 3.11 or 3.12 is recommended. From the repository root:

```sh
python -m venv .venv
# PowerShell: .venv\Scripts\Activate.ps1   |   macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Reproducing the results

### 1. Theory (Figs. 1–3, Tables III–V, Appendix A)

Run the unit tests and full-catalog verification (checks all 38 tabulated sequences against Eqs. (10)–(12) and recomputes the Table V disk areas via $2^{20}$ scrambled Sobol points; ~1 min):

```sh
python -m pytest -q theory/tests
python theory/scripts/verify_catalog.py
```

Regenerate Figures 1–2 (square pulses) and verify Figure 3 (two- and five-level cosine-DRAG) against the archived $401\times 401$ grids:

```sh
python theory/scripts/execute_notebooks.py --only square
python theory/scripts/reproduce_figure3.py --verify
```

To recompute the full $401\times 401$ Figure 3 grids from scratch (~20 min on a desktop CPU), run either:

```sh
python theory/scripts/reproduce_figure3.py --recompute
# or execute both notebooks end-to-end:
python theory/scripts/execute_notebooks.py --require-figure3
```

### 2. Hardware data (Figs. 4–5 and per-qubit plots)

Verify SHA-256 checksums across all 12 archived IQM jobs and regenerate the processed tables, ensemble PDF panels, and per-qubit PNGs:

```sh
python experiment/reproduce.py
```

### 3. Five-level DRAG model vs. hardware (Appendix C, Fig. 6, Table II, Sec. V)

```sh
python model_vs_hardware/reproduce.py
python model_vs_hardware/paper_numbers.py
python -m pytest -q model_vs_hardware/tests
```

### 4. Device calibration snapshots

```sh
python calibration/reproduce.py
```

See [`calibration/README.md`](calibration/README.md) for extraction details from the raw quality-metric JSON files.

## Paper-to-repository map

| Manuscript result | Code / Output |
|---|---|
| Tables III–V (phase catalogs) | `theory/data/pulses.json` |
| Appendix A (residuals, Sobol disk areas) | `theory/scripts/verify_catalog.py` → `theory/results/catalog_checks/` |
| Figs. 1–2 | `theory/notebooks/01_figures_1_2_square_pulses.ipynb` → `theory/results/figures_1_2/` |
| Fig. 3 | `theory/notebooks/02_figure_3_iqm_drag.ipynb` or `theory/scripts/reproduce_figure3.py` → `theory/results/figure_3/` |
| Figs. 4–5 & per-qubit plots | `experiment/reproduce.py` → `experiment/figures/`, `experiment/individual_qubits/` |
| Sec. V summary numbers | `model_vs_hardware/paper_numbers.py` → `model_vs_hardware/results/paper_numbers.json` |
| Fig. 6, Table II, Appendix C | `model_vs_hardware/reproduce.py` → `model_vs_hardware/results/` |
| Calibration snapshots ($T_1$, $T_2$, PRX & readout errors) | `calibration/reproduce.py` → `calibration/data/`, `calibration/figures/` |

## Citation & License

Citation metadata is provided in [`CITATION.cff`](CITATION.cff). Code is released under the [MIT License](LICENSE).
