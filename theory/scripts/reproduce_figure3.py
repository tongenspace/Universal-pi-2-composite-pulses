"""Verify or regenerate Figure 3 (two- and five-level cosine-DRAG contours).

Uses theory/data/figure3_parameters.json and theory/data/pulses.json.

Modes:
  --verify              Check calibrated ODE propagators against the archived
                        Figure 3 data (default).
  --plot-from-archive   Verify the archive and re-render Figure 3 from the
                        archived 401x401 population grids.
  --recompute           Recompute the full 401x401 grids, accuracy checks,
                        diagnostics, and PDFs from scratch (~20 min on CPU).
"""
import argparse
import json
import platform
import sys
from pathlib import Path
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from uvh_validation.catalog import FIGURE3, phases as catalog_phases
from uvh_validation.drag import (
    calibration_residual,
    configuration_issues,
    drag_primitive,
    hamiltonian,
    parameters_from_config,
    populations as drag_populations,
)
from uvh_validation.plotting import contour_figure
from uvh_validation.su2 import final_state

CONFIG_PATH = ROOT / "data/figure3_parameters.json"
OUTPUT_DIR = ROOT / "results/figure_3"
ARTIFACT_DIR = OUTPUT_DIR / "artifacts/iqm_drag"
MODEL_KEY_BY_LEVELS = {2: "two_level", 3: "three_level_nominal_diagnostic", 5: "five_level"}


def load_config():
    config = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    issues = configuration_issues(config)
    if issues:
        raise ValueError("Invalid Figure 3 parameter configuration:\n" + "\n".join(issues))
    return config


def render_pulse_figure(config, *, pulse_path=None, preview_path=None):
    pulse_path = pulse_path or (OUTPUT_DIR / "figure_3_iqm_pulse.pdf")
    preview_path = preview_path or (ARTIFACT_DIR / "pulse.png")
    duration_ns = float(config["duration_ns"])
    i_coeff = float(config["waveform_i_coefficient"])
    q_coeff = float(config["waveform_q_coefficient"])

    def waveform(t_ns):
        angle = np.pi * np.asarray(t_ns) / duration_ns
        return i_coeff * np.sin(angle) ** 2, q_coeff * np.sin(2 * angle)

    time_ns = np.linspace(0, duration_ns, 1001)
    sample_times_ns = (np.arange(32) + 0.5) * duration_ns / 32
    in_phase, quadrature = waveform(time_ns)
    sample_i, sample_q = waveform(sample_times_ns)

    fig, ax = plt.subplots(figsize=(7, 3.8))
    try:
        ax.plot(time_ns, in_phase, color="#1f77b4", label=r"$I(t)=0.2\,w_I(t)$")
        ax.plot(time_ns, quadrature, color="#d62728", label=r"$Q(t)=-0.042\,w_Q(t)$")
        ax.plot(sample_times_ns, sample_i, "o", color="#1f77b4", markersize=4,
                markeredgecolor="black", markeredgewidth=0.4)
        ax.plot(sample_times_ns, sample_q, "s", color="#d62728", markersize=4,
                markeredgecolor="black", markeredgewidth=0.4)
        ax.axhline(0, color="black", linewidth=0.6)
        ax.set(xlabel="Time [ns]", ylabel="Amplitude [a.u.]", xlim=(-0.5, duration_ns + 0.5))
        ax.minorticks_on()
        ax.grid(which="major", color="0.85", linewidth=0.6)
        ax.grid(which="minor", color="0.9", linestyle=":", linewidth=0.5)
        ax.legend(frameon=False)
        pulse_path.parent.mkdir(parents=True, exist_ok=True)
        preview_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(pulse_path, bbox_inches="tight")
        fig.savefig(preview_path, dpi=180, bbox_inches="tight")
    finally:
        plt.close(fig)
    return sample_times_ns, sample_i, sample_q


def render_contour_figure(detuning_axis, amplitude_axis, populations, sequence_names,
                          *, plot_grid_size=2401, figure_path=None, preview_path=None):
    figure_path = figure_path or (OUTPUT_DIR / "figure_3_iqm_two_vs_five_level_drag.pdf")
    preview_path = preview_path or (ARTIFACT_DIR / "figure_3.png")
    fine_x = np.linspace(-0.2, 0.2, plot_grid_size)
    fine_ratio = np.linspace(0.8, 1.2, plot_grid_size)

    panels = []
    for row, name in enumerate(sequence_names):
        for levels in (2, 5):
            spline = RectBivariateSpline(amplitude_axis, detuning_axis, populations[levels][row, :, :, 1] - 0.5)
            panels.append((name, np.asarray(spline(fine_ratio, fine_x))))

    fig = contour_figure(fine_x, fine_ratio, panels, nrows=len(sequence_names))
    try:
        figure_path.parent.mkdir(parents=True, exist_ok=True)
        preview_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(figure_path, bbox_inches="tight")
        fig.savefig(preview_path, dpi=180, bbox_inches="tight")
    finally:
        plt.close(fig)


def verify_archive(config, *, plot_from_archive=False):
    run = json.loads((ARTIFACT_DIR / "run.json").read_text(encoding="utf-8"))
    archive = np.load(ARTIFACT_DIR / "figure_3_data.npz", allow_pickle=False)
    ideal_primitive = np.array([[1, -1j], [-1j, 1]], dtype=complex) / np.sqrt(2)
    by_key = {(row["levels"], row["sequence"]): row for row in run["nominal_results"]}
    omega_ref_MHz = float(config["omega_ref_MHz"])

    for levels, model_key in MODEL_KEY_BY_LEVELS.items():
        params = parameters_from_config(config, model_key)
        cal = run["calibrations"][str(levels)]
        assert abs(cal["gain"] - params.kappa) < 1e-12
        assert abs(cal["offset"] * omega_ref_MHz - params.carrier_offset_MHz) < 1e-10
        u_nom = drag_primitive(1.0, 0.0, params, rtol=2e-12, atol=2e-14)
        res = calibration_residual(u_nom)
        assert np.max(np.abs(res)) < 1e-11, f"Calibration residual too large for {model_key}: {res}"
        prop_diff = float(np.max(np.abs(u_nom - archive[f"nominal_propagators_{levels}"])))
        assert prop_diff < 2e-10, f"Nominal propagator mismatch for {model_key}: {prop_diff}"
        for name in FIGURE3:
            p = catalog_phases(name)
            state = final_state(u_nom, p)
            p0, p1, leakage = drag_populations(u_nom, p)
            fidelity = float(abs(np.vdot(final_state(ideal_primitive, p), state[:2])) ** 2)
            ref = by_key[(levels, name)]
            assert abs(p1 - ref["P1"]) < 1e-10
            assert abs(leakage - ref["leakage"]) < 1e-10
            assert abs(fidelity - ref["state_fidelity"]) < 1e-10
            assert abs(p0 + p1 + leakage - 1.0) < 1e-10
        print(f"[OK] {model_key} (L={levels}): kappa={params.kappa:.10f}, "
              f"offset={params.carrier_offset_MHz:.6f} MHz, max|U-U_arch|={prop_diff:.2e}")

    check_points = archive["check_points"]
    sample_indices = np.array([0, 4, 12, 20, 24, 30, 100])
    det = check_points[sample_indices, 0]
    amp = check_points[sample_indices, 1]
    for levels, model_key in ((2, "two_level"), (5, "five_level")):
        params = parameters_from_config(config, model_key)
        u_off = drag_primitive(amp, det, params, rtol=2e-12, atol=2e-14)
        off_diff = float(np.max(np.abs(u_off - archive[f"check_propagators_{levels}"][sample_indices])))
        assert off_diff < 2e-9, f"Off-nominal mismatch for {model_key}: {off_diff}"
        print(f"[OK] {model_key} off-nominal check ({len(sample_indices)} pts): max|U-U_arch|={off_diff:.2e}")

    if plot_from_archive:
        pops = {2: archive["populations_2"], 5: archive["populations_5"]}
        render_contour_figure(
            archive["detuning_axis"], archive["amplitude_axis"], pops,
            tuple(run["sequence_names"]),
            plot_grid_size=int(run["plot_grid"]),
        )
        print(f"[OK] Re-rendered {OUTPUT_DIR / 'figure_3_iqm_two_vs_five_level_drag.pdf'}")


def _phase_covariance_error(params):
    test_phases = [0.13, -0.82, 0.41]
    a, d = 1.073, 0.137
    u = drag_primitive(a, d, params, rtol=2e-11, atol=2e-13)
    cached = final_state(u, test_phases)
    direct = np.eye(params.levels, dtype=complex)[:, 0]
    for phi in test_phases:
        sol = solve_ivp(
            lambda t, y: -1j * (hamiltonian(t, a, d, params, phase=phi) @ y),
            (0, params.duration_ns), direct, method="DOP853",
            rtol=2e-12, atol=2e-14, max_step=params.duration_ns / 32,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        direct = sol.y[:, -1]
    return float(np.max(np.abs(cached - direct)))


def recompute_all(config, *, grid_size=401, plot_grid_size=2401, batch_size=256):
    duration_ns = float(config["duration_ns"])
    omega_ref_MHz = float(config["omega_ref_MHz"])
    anharmonicity_MHz = float(config["anharmonicity_MHz"])
    sequence_names = tuple(FIGURE3)
    seq_phases = {name: catalog_phases(name) for name in sequence_names}
    ideal_primitive = np.array([[1, -1j], [-1j, 1]], dtype=complex) / np.sqrt(2)
    ideal_states = np.array([final_state(ideal_primitive, seq_phases[n]) for n in sequence_names])

    sample_times_ns, sample_i, sample_q = render_pulse_figure(config)

    calibrations = {}
    params_by_levels = {}
    nominal_propagators, nominal_states = {}, {}
    nominal_rows, nominal_checks, phase_check = [], {}, {}

    for levels, model_key in MODEL_KEY_BY_LEVELS.items():
        params = parameters_from_config(config, model_key)
        params_by_levels[levels] = params
        calibrations[levels] = dict(
            gain=float(params.kappa),
            offset=float(params.carrier_offset_MHz / omega_ref_MHz),
        )
        phase_check[levels] = _phase_covariance_error(params)
        assert phase_check[levels] < 2e-10

        u_nom = drag_primitive(1.0, 0.0, params, rtol=1e-12, atol=1e-14)
        u_tight = drag_primitive(1.0, 0.0, params, rtol=2e-13, atol=2e-15)
        states = np.array([final_state(u_nom, seq_phases[n]) for n in sequence_names])
        tight_states = np.array([final_state(u_tight, seq_phases[n]) for n in sequence_names])
        pop_change = float(np.max(np.abs(np.abs(states) ** 2 - np.abs(tight_states) ** 2)))
        norm_defect = float(np.max(np.abs((np.abs(states) ** 2).sum(axis=1) - 1.0)))
        cal_res = float(np.max(np.abs(calibration_residual(u_nom))))
        assert pop_change < 2e-9 and norm_defect < 2e-9 and cal_res < 5e-12

        nominal_propagators[levels] = u_nom
        nominal_states[levels] = states
        nominal_checks[levels] = dict(
            max_population_change=pop_change,
            max_norm_defect=norm_defect,
            calibration_residual=cal_res,
            max_phase_covariance_error=phase_check[levels],
        )
        for idx, name in enumerate(sequence_names):
            pop = np.abs(states[idx]) ** 2
            leakage = float(pop[2:].sum())
            fidelity = float(abs(np.vdot(ideal_states[idx], states[idx, :2])) ** 2)
            nominal_rows.append(dict(
                levels=levels, sequence=name, P1=float(pop[1]),
                population_error=float(abs(pop[1] - 0.5)),
                leakage=leakage, state_fidelity=fidelity,
            ))

    detuning_axis = np.linspace(-0.2, 0.2, grid_size)
    amplitude_axis = np.linspace(0.8, 1.2, grid_size)
    x_grid, ratio_grid = np.meshgrid(detuning_axis, amplitude_axis)
    x_points, ratio_points = x_grid.ravel(), ratio_grid.ravel()
    populations, sweep_checks = {}, {}

    for levels in (2, 5):
        started = perf_counter()
        params = params_by_levels[levels]
        values = np.empty((len(sequence_names), len(x_points), levels))
        max_unitarity = max_norm_defect = 0.0
        for start in range(0, len(x_points), batch_size):
            stop = min(start + batch_size, len(x_points))
            u = drag_primitive(
                ratio_points[start:stop], x_points[start:stop], params,
                rtol=2e-11, atol=2e-13, batch_size=batch_size,
            )
            defect = u.conj().swapaxes(-1, -2) @ u - np.eye(levels)
            max_unitarity = max(max_unitarity, float(np.max(np.abs(defect))))
            for idx, name in enumerate(sequence_names):
                pop = np.abs(final_state(u, seq_phases[name])) ** 2
                values[idx, start:stop] = pop
                max_norm_defect = max(max_norm_defect, float(np.max(np.abs(pop.sum(axis=1) - 1.0))))
        assert max_unitarity < 2e-9 and max_norm_defect < 2e-9
        populations[levels] = values.reshape(len(sequence_names), grid_size, grid_size, levels)
        sweep_checks[levels] = dict(
            seconds=perf_counter() - started,
            max_unitarity_defect=max_unitarity,
            max_norm_defect=max_norm_defect,
        )
        print(f"[OK] Recomputed L={levels} ({grid_size}x{grid_size}) in {sweep_checks[levels]['seconds']:.1f}s")

    # Off-grid accuracy checks matching 02_figure_3_iqm_drag.ipynb
    check_x, check_ratio = np.meshgrid(np.linspace(-0.2, 0.2, 5), np.linspace(0.8, 1.2, 5))
    random_points = np.random.default_rng(20260914).uniform([-0.2, 0.8], [0.2, 1.2], (8, 2))
    rng = np.random.default_rng(20260915)
    cells = rng.integers(0, grid_size - 1, size=(256, 2))
    center, radius = (grid_size - 1) // 2, max(2, grid_size // 40)
    lo, hi = max(0, center - radius), min(grid_size - 1, center + radius)
    cells[:128] = rng.integers(lo, hi, size=(128, 2))
    off_grid = np.column_stack([
        (detuning_axis[cells[:, 0]] + detuning_axis[cells[:, 0] + 1]) / 2,
        (amplitude_axis[cells[:, 1]] + amplitude_axis[cells[:, 1] + 1]) / 2,
    ])
    check_points = np.vstack([
        np.column_stack([check_x.ravel(), check_ratio.ravel()]),
        random_points,
        off_grid,
    ])

    check_propagators, check_states, accuracy_checks = {}, {}, {}
    for levels in (2, 5):
        params = params_by_levels[levels]
        ordinary = drag_primitive(check_points[:, 1], check_points[:, 0], params, rtol=2e-11, atol=2e-13)
        tighter = drag_primitive(check_points[:, 1], check_points[:, 0], params, rtol=1e-12, atol=1e-14)
        states = np.array([final_state(ordinary, seq_phases[n]) for n in sequence_names])
        tight_states = np.array([final_state(tighter, seq_phases[n]) for n in sequence_names])
        single_error = 0.0
        for index in (0, 4, 12, 20, 24):
            single = drag_primitive(check_points[index, 1], check_points[index, 0], params, rtol=1e-12, atol=1e-14)
            single_error = max(single_error, float(np.max(np.abs(single - ordinary[index]))))
        interp_errors = {}
        for idx, name in enumerate(sequence_names):
            spline = RectBivariateSpline(amplitude_axis, detuning_axis, populations[levels][idx, :, :, 1] - 0.5)
            interpolated = spline.ev(off_grid[:, 1], off_grid[:, 0])
            direct = np.abs(tight_states[idx, 33:, 1]) ** 2 - 0.5
            interp_errors[name] = float(np.max(np.abs(interpolated - direct)))
        accuracy_checks[levels] = dict(
            max_propagator_change=float(np.max(np.abs(ordinary - tighter))),
            max_state_change=float(np.max(np.abs(states - tight_states))),
            max_population_change=float(np.max(np.abs(np.abs(states) ** 2 - np.abs(tight_states) ** 2))),
            max_single_point_change=single_error,
            max_phase_covariance_error=phase_check[levels],
            interpolation_error_by_sequence=interp_errors,
        )
        check_propagators[levels] = ordinary
        check_states[levels] = states

    render_contour_figure(
        detuning_axis, amplitude_axis, populations, sequence_names,
        plot_grid_size=plot_grid_size,
    )
    metadata = dict(
        model=dict(
            duration_ns=duration_ns, duration=float(np.pi),
            anharmonicity=anharmonicity_MHz / omega_ref_MHz,
            i_coefficient=config["waveform_i_coefficient"],
            q_coefficient=config["waveform_q_coefficient"],
            q_over_i=config["q_over_i"], drag=config["drag_coefficient"],
            levels=[2, 5], nominal_levels=[2, 3, 5],
        ),
        grid=grid_size, plot_grid=plot_grid_size, batch_size=batch_size,
        rtol=2e-11, atol=2e-13,
        sequence_names=list(sequence_names),
        phases_rad={n: p.tolist() for n, p in seq_phases.items()},
        calibrations={str(k): v for k, v in calibrations.items()},
        sweep_checks={str(k): v for k, v in sweep_checks.items()},
        accuracy_checks={str(k): v for k, v in accuracy_checks.items()},
        nominal_results=nominal_rows,
        nominal_checks={str(k): v for k, v in nominal_checks.items()},
        state_fidelity_definition="Squared overlap with the ideal Rx(pi/2) sequence state acting on |0>.",
        versions=dict(
            python=platform.python_version(), numpy=np.__version__,
            scipy=scipy.__version__, matplotlib=matplotlib.__version__,
        ),
    )
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    arrays = dict(
        detuning_axis=detuning_axis, amplitude_axis=amplitude_axis,
        check_points=check_points, ideal_states=ideal_states,
        sample_times_ns=sample_times_ns, sample_i=sample_i, sample_q=sample_q,
    )
    for levels in (2, 5):
        arrays[f"populations_{levels}"] = populations[levels]
        arrays[f"check_propagators_{levels}"] = check_propagators[levels]
        arrays[f"check_states_{levels}"] = check_states[levels]
    for levels in (2, 3, 5):
        arrays[f"nominal_propagators_{levels}"] = nominal_propagators[levels]
        arrays[f"nominal_states_{levels}"] = nominal_states[levels]
    np.savez_compressed(ARTIFACT_DIR / "figure_3_data.npz", **arrays)
    (ARTIFACT_DIR / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Saved Figure 3 outputs under {OUTPUT_DIR}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="Verify parameters against archived Figure 3 data (default).")
    mode.add_argument("--plot-from-archive", action="store_true", help="Verify archive and re-render the Figure 3 PDF.")
    mode.add_argument("--recompute", action="store_true", help="Recompute full Figure 3 grids and PDFs from scratch.")
    parser.add_argument("--grid-size", type=int, default=401)
    parser.add_argument("--plot-grid-size", type=int, default=2401)
    args = parser.parse_args()
    config = load_config()
    if args.recompute:
        recompute_all(config, grid_size=args.grid_size, plot_grid_size=args.plot_grid_size)
    else:
        verify_archive(config, plot_from_archive=args.plot_from_archive)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
