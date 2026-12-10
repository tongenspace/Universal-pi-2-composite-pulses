# IQM Garnet single-qubit calibration

Single-qubit calibration snapshots of the 20-qubit IQM Garnet processor recorded on **5 and 15 September 2026** (seven metrics per qubit, 280 observations total). These snapshots provide device-level context for the hardware experiments in Section V (PRX gate error, readout errors, $T_1$, Ramsey $T_2$, and echo $T_2$); they do not measure the performance of the composite sequences themselves.

[Executed notebook](garnet_single_qubit_calibration.ipynb) ·
[CSV data](data/garnet_single_qubit.csv) ·
[JSON data](data/garnet_single_qubit.json)

![PRX gate error by qubit on 15 September 2026](figures/prx_graph_view_2026-09-15.png)

## Contents

| Path | Description |
|---|---|
| `source/` | Raw IQM quality-metric JSON exports named by date and calibration-set ID |
| `data/garnet_single_qubit.json` | Selected single-qubit observations in original units, with metadata and source SHA-256 hashes |
| `data/garnet_single_qubit.csv` | Long-form table with converted values (%, µs) and uncertainties |
| `data/README.md` | Field definitions and unit conversions |
| `garnet_single_qubit_calibration.ipynb` | Executed analysis and plotting notebook |
| `figures/` | PNG and SVG plots plus `summary_statistics.csv` |
| `extract_calibration.py` | Rebuilds `data/` from `source/` |
| `reproduce.py` | Re-runs the notebook and regenerates `figures/` |

## Reproducing the figures

From the repository root, after installing the root `requirements.txt`:

```sh
python calibration/reproduce.py
```

To rebuild `data/garnet_single_qubit.{json,csv}` from the raw files in `source/`:

```sh
python calibration/extract_calibration.py calibration/source/2026-09-05_calibration_set_ID_81888b1e-7319-46e1-864d-9ad50ea93e94_quality_metrics.json calibration/source/2026-09-15_calibration_set_ID_bebc6c4d-7ae3-4784-8ce5-d72ea62dd621_quality_metrics.json
```

## Notes on units and metrics

- PRX and readout errors are reported as `100 * (1 - fidelity)` in percent; $T_1$ and $T_2$ are converted from seconds to microseconds. Uncertainties are scaled by the same factor (IQM's export does not specify a confidence level or distribution).
- Readout fidelity and directional errors (`0→1`, `1→0`) are taken from `metrics.ssro.measure_fidelity.constant` (excluding the separate `metrics.ssro.measure.constant` family as well as two-qubit and QND metrics). See [`data/README.md`](data/README.md) for the exact field names.

![Five main metrics for both dates](figures/single_qubit_overview.png)

## Source snapshots

| Date | Calibration-set ID | Created (UTC) |
|---|---|---|
| 2026-09-05 | `81888b1e-7319-46e1-864d-9ad50ea93e94` | `2026-09-05T16:29:09.513375Z` |
| 2026-09-15 | `bebc6c4d-7ae3-4784-8ce5-d72ea62dd621` | `2026-09-15T02:28:16.732049Z` |
