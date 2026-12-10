# Five-level DRAG model vs. IQM Garnet hardware data

Compares the five-level cosine-DRAG model of Section IV C (using the fixed parameters in `theory/data/figure3_parameters.json` and the phase lists in `theory/data/pulses.json`, with no fitted parameters) against all 72 measured curves of Figs. 4 and 5 (Appendix C, Fig. 6, and Table II). Also recomputes the hardware summary statistics quoted in Section V.

## Usage

From the repository root (after installing the root `requirements.txt`):

```sh
python model_vs_hardware/reproduce.py
python model_vs_hardware/paper_numbers.py
python -m pytest -q model_vs_hardware/tests
```

`reproduce.py` runs in about 25 seconds using the shared DOP853 solver in `theory/uvh_validation/drag.py`.

## Inputs

- `experiment/data/processed/figure_data/*.csv` — ensemble-averaged $\langle P_1^{(q)}\rangle_q$ and SEM across 20 qubits
- `experiment/data/processed/per_qubit/*.csv` — per-qubit populations (used by `paper_numbers.py`)
- `calibration/data/garnet_single_qubit.csv` — PRX error, $T_1$, and $T_2$ snapshots (used by `paper_numbers.py`)
- `theory/data/pulses.json` — tabulated UVH phase sequences
- `theory/data/figure3_parameters.json` — calibrated five-level DRAG parameters ($T = 16\,\mathrm{ns}$, anharmonicity $-250\,\mathrm{MHz}$, $\kappa = 0.9954$, carrier offset $-1.92\,\mathrm{MHz}$, $\beta = -1.07\,\mathrm{ns}$)

## Outputs (`results/`)

| File | Description |
|---|---|
| `metrics.csv` | Per-curve RMS, max deviation, mean signed offset, mean SEM, and max leakage (72 rows) |
| `model_curves.csv` | Dense five-level DRAG model curves for all 72 sweeps |
| `summary.json` | Aggregate RMS range, native-pulse detuning slope, leakage bound, and phase-sign check |
| `appendix_table.tex` | LaTeX tabular for Table II (RMS $\times 10^3$) |
| `paper_numbers.json` | Section V summary numbers produced by `paper_numbers.py` |
| `figures/appendix_detuning_representative.{pdf,png}` | Fig. 6 representative detuning overlays |
| `figures/all_detuning_sweeps.{pdf,png}` | Overlays for all 36 detuning curves (Fig. 5) |
| `figures/all_amplitude_sweeps.{pdf,png}` | Overlays for all 36 Rabi-frequency curves (Fig. 4) |

Sweeps: **A**, $\eta$ at $\Delta = 0$; **B**, $\eta$ at $\Delta/2\pi = 2.5\,\mathrm{MHz}$; **C**, $\Delta$ at $\eta = 0$; **D**, $\Delta$ at $\eta = 0.07$.
