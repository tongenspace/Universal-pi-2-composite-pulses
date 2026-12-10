# Calibration data dictionary

`garnet_single_qubit.json` stores the selected single-qubit observations from the two IQM Garnet quality-metric exports (`../source/`) in their original units and precision, together with source metadata and SHA-256 hashes. `garnet_single_qubit.csv` is the corresponding long-form table ordered by snapshot date, qubit index, and metric (2 snapshots × 20 qubits × 7 metrics = 280 rows).

| Metric | Description | CSV unit | Conversion |
|---|---|---|---|
| `prx_error` | Single-qubit PRX gate error | `%` | `100 * (1 - value)` |
| `t1` | Relaxation time $T_1$ | `us` | `1e6 * value` |
| `t2_ramsey` | Ramsey coherence time $T_2^*$ | `us` | `1e6 * value` |
| `t2_echo` | Echo coherence time $T_2^{\mathrm{echo}}$ | `us` | `1e6 * value` |
| `readout_error` | Readout error (`measure_fidelity` family) | `%` | `100 * (1 - value)` |
| `readout_0_to_1` | Directional readout error $0 \to 1$ | `%` | `100 * value` |
| `readout_1_to_0` | Directional readout error $1 \to 0$ | `%` | `100 * value` |

## CSV columns

| Column(s) | Meaning |
|---|---|
| `snapshot_date` | Date prefix from the source filename (ISO format) |
| `calibration_set_id` | Source `describes_id` |
| `quality_metric_set_id` | Source `observation_set_id` |
| `qubit`, `qubit_index` | Qubit label (`QB1`–`QB20`) and numeric index (`1`–`20`) |
| `metric`, `value`, `unit` | Metric name, converted value, and display unit |
| `uncertainty` | Scaled uncertainty reported by IQM (percentage points or µs; confidence level unspecified) |
| `source_value`, `source_unit`, `source_uncertainty` | Unconverted source values (empty unit = dimensionless) |
| `source_dut_field` | Exact IQM field identifier (e.g. `metrics.rb.prx.drag_crf_sx.QB1.fidelity:par=d2`) |
| `observation_id` | IQM observation identifier |
| `observation_invalid`, `set_invalid` | Validity flags from the export (`False` for all retained rows) |
| `quality_set_created_timestamp`, `quality_set_end_timestamp` | Quality-set UTC timestamps |
| `observation_created_timestamp`, `observation_modified_timestamp` | Per-observation timestamps as recorded in the export |
| `source_filename`, `source_sha256` | Source JSON filename in `../source/` and its SHA-256 digest |

The field allowlist is defined in `../extract_calibration.py`. Two-qubit gates, couplers, QND metrics, single-qubit Clifford benchmarks, and the separate `metrics.ssro.measure.constant` readout family are excluded.
